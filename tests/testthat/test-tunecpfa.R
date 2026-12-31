samesign <- 
  function(x, target) 
{
    return(x %*% diag(sign(colSums(x * target)), ncol(x)))
}

plain <- 
  function(x) 
{
    return(matrix(as.numeric(x), nrow(x)))
}

test_that("tunecpfa() returns one set of results for each value of 'nfac'", {
  object <- tuned()$object
  expect_s3_class(object, "tunecpfa")
  expect_equal(object$opt.param$nfac, 1:2)
  expect_equal(object$kcv.error$nfac, 1:2)
  expect_equal(object$method, 1:6)
  expect_equal(object$family, "binomial")
  expect_equal(sapply(object$train.weights, dim), rbind(c(45, 45), 1:2))
  for (p in names(params)) {
     expect_true(all(object$opt.param[[p]] %in% params[[p]]), label = p)
  }
  errors <- unlist(object$kcv.error[, -1])
  expect_true((all(errors >= 0)) && (all(errors <= 1)))
  expect_length(object$opt.model[[2]], 6)
  expect_s3_class(object$opt.model[[2]][[1]], "cv.glmnet")
  expect_s3_class(object$opt.model[[2]][[2]], "svm")
  expect_s3_class(object$opt.model[[2]][[3]], "randomForest")
  expect_s3_class(object$opt.model[[2]][[4]], "nnet")
  expect_s3_class(object$opt.model[[2]][[5]], "rda")
  expect_s3_class(object$opt.model[[2]][[6]], "xgb.Booster")
})

test_that("tunecpfa() uses standardized weights from package multiway", {
  for (model in c("parafac", "parafac2")) {
     for (modes in 3:4) {
        dat <- makedata(model, modes)
        object <- tfit(dat$x, dat$y, model, modes = modes, 
                       foldid = rep(1:3, 20))
        set.seed(10)
        fit <- multiwayfit[[model]](dat$x, nfac = 2, nstart = 2, 
                                    verbose = FALSE, 
                                    const = constraint(model, modes))
        last <- fit[[c("C", "D")[modes - 2]]]
        expect_equal(plain(object$train.weights[[1]]), plain(scale(last)))
        expect_equal(object$Bweights[[1]], fit$B)
        expect_equal(object$scenters[[1]], colMeans(last))
        expect_equal(object$const, constraint(model, modes))
     }
  }
})

test_that("tunecpfa() uses principal component scores for model 'pca'", {
  dat <- makedata("pca")
  pca <- prcomp(dat$x)
  object <- tfit(dat$x, dat$y, "pca", nfac = 1:3)
  scores <- plain(object$train.weights[[3]])
  expect_equal(samesign(scores, pca$x[, 1:3]), plain(scale(pca$x[, 1:3])))
  loadings <- object$Aweights[[3]]
  expect_equal(samesign(loadings, pca$rotation[, 1:3]), 
               plain(pca$rotation[, 1:3]))
  object <- tfit(dat$x, dat$y, "pca", nfac = 2, pcarot = "varimax", 
                 compscale = FALSE)
  loadings <- object$Aweights[[1]]
  expect_equal(plain(object$train.weights[[1]]), 
               plain(scale(dat$x, scale = FALSE) %*% loadings))
  rotated <- unclass(varimax(pca$rotation[, 1:2])$loadings)
  expect_equal(sort(colSums(loadings^4)), sort(colSums(rotated^4)), 
               ignore_attr = TRUE)
})

test_that("tunecpfa() does not rescale weights when 'compscale' is FALSE", {
  dat <- makedata()
  foldid <- rep(1:3, 20)
  one <- tfit(dat$x, dat$y, foldid = foldid)
  two <- tfit(dat$x, dat$y, foldid = foldid, compscale = FALSE)
  expect_equal(plain(scale(two$train.weights[[1]])), 
               plain(one$train.weights[[1]]))
  expect_false(two$scenters[[1]])
  expect_false(two$sscales[[1]])
})

test_that("tunecpfa() adds features from input 'z' (bug 10)", {
  dat <- makedata()
  z <- matrix(rnorm(120, 5, 3), 60, dimnames = list(NULL, c("age", "dose")))
  object <- tfit(dat$x, dat$y, method = c("PLR", "RF"), z = z)
  features <- object$train.weights[[1]]
  expect_equal(dim(features), c(60, 4))
  expect_equal(plain(features[, 3:4]), plain(scale(z)))
  expect_output(print(object), "Additional Features Included:\\s+2")
})

test_that("tunecpfa() gives the same results for any mode of the array", {
  dat <- makedata()
  foldid <- rep(1:3, 20)
  hand <- tfit(dat$x, dat$y, foldid = foldid)
  object <- tfit(aperm(dat$x, c(3, 1, 2)), dat$y, cmode = 1, foldid = foldid)
  expect_equal(object$train.weights, hand$train.weights)
  expect_equal(object$kcv.error, hand$kcv.error)
  dat <- makedata("pca")
  hand <- tfit(dat$x, dat$y, "pca")
  object <- tfit(t(dat$x), dat$y, "pca", cmode = 2)
  expect_equal(object$train.weights, hand$train.weights)
  object <- tfit(array(t(dat$x), c(11, 1, 60)), dat$y, "pca")
  expect_equal(object$train.weights, hand$train.weights)
})

test_that("tunecpfa() stores cross-validation errors for its folds", {
  dat <- makedata(nclass = 3)
  foldid <- rep(1:3, each = 20)
  object <- tfit(dat$x, dat$y, method = "SVM", family = "multi", 
                 foldid = foldid)
  svm.grid <- expand.grid(params$gamma, params$cost)
  out <- kcv.svm(object$train.weights[[1]], dat$y, foldid = foldid, 
                 nfolds = 3, svm.grid = svm.grid, scale = FALSE, 
                 class.weights = object$priorweights$frac)
  expect_equal(object$kcv.error$error.svm, out$error)
  expect_equal(object$opt.param$cost, svm.grid[out$svm.grid.id, 2])
})

test_that("tunecpfa() reports errors in the units of a numeric response", {
  dat <- makedata()
  foldid <- rep(1:3, 20)
  object <- tfit(dat$x, dat$ynum, method = regmethods, family = "gaussian",
                 foldid = foldid)
  expect_equal(object$ycenter, mean(dat$ynum))
  expect_equal(object$yscale, sd(dat$ynum))
  standard <- (dat$ynum - mean(dat$ynum)) / sd(dat$ynum)
  svm.grid <- expand.grid(params$gamma, params$cost, 0.1)
  out <- kcv.svm(object$train.weights[[1]], standard, foldid = foldid, 
                 nfolds = 3, svm.grid = svm.grid, scale = FALSE, 
                 family = "gaussian")
  expect_equal(object$kcv.error$error.svm, out$error * var(dat$ynum))
  expect_true(is.na(object$kcv.error$error.rda))
  fourfold <- tfit(dat$x, 4 * dat$ynum, method = regmethods, 
                   family = "gaussian", foldid = foldid)
  expect_equal(fourfold$kcv.error[-1], 16 * object$kcv.error[-1])
  expect_equal(fourfold$opt.param, object$opt.param)
})

test_that("tunecpfa() tunes 'epsilon' for a numeric response", {
  dat <- makedata()
  param <- list(gamma = 0.1, cost = 1, epsilon = c(0.9, 0.5))
  object <- tfit(dat$x, dat$ynum, method = "SVM", family = "gaussian", 
                 parameters = param, foldid = rep(1:3, 20))
  svm.grid <- expand.grid(0.1, 1, c(0.5, 0.9))
  standard <- (dat$ynum - mean(dat$ynum)) / sd(dat$ynum)
  out <- kcv.svm(object$train.weights[[1]], standard, foldid = rep(1:3, 20), 
                 nfolds = 3, svm.grid = svm.grid, scale = FALSE, 
                 family = "gaussian")
  epsilon <- svm.grid[out$svm.grid.id, 3]
  expect_equal(object$opt.param$epsilon, epsilon)
  expect_equal(object$opt.model[[1]][[2]]$epsilon, epsilon)
  expect_equal(object$kcv.error$error.svm, out$error * var(dat$ynum))
  expect_null(tuned()$object$opt.param$epsilon)
  param$epsilon <- c(0.5, 9)
  object <- tfit(dat$x, dat$ynum, "pca", method = "SVM", family = "gaussian", 
                 parameters = param)
  expect_equal(object$opt.param$epsilon, 0.5)
  expect_true(all(is.finite(predict(object, dat$x, type = "response")[[1]])))
  param$epsilon <- 9
  expect_error(tfit(dat$x, dat$ynum, "pca", method = "SVM", 
                    family = "gaussian", parameters = param), "too large")
})

test_that("tunecpfa() weights observations by the inverse of 'prior'", {
  dat <- makedata("pca", nclass = 3)
  two <- factor(rep(c(0, 0, 0, 1), 15))
  three <- factor(rep(c(0, 0, 0, 1, 1, 2), 10))
  for (prior in list(c(0.75, 0.25), c(0.2, 0.8), c(3, 2, 1) / 6, 
                     c(0.2, 0.7, 0.1))) {
     y <- two
     family <- "binomial"
     if (length(prior) == 3) {
       y <- three
       family <- "multinomial"
     }
     hand <- mean(prior[y]) / prior
     arg <- list(dat$x, y, "pca", family = family, prior = prior)
     out <- do.call(tfit, arg)$priorweights
     expect_equal(out$weight, hand[y], ignore_attr = TRUE)
     expect_equal(out$frac, hand, ignore_attr = TRUE)
     expect_equal(names(out$frac), levels(y))
     expect_equal(out$pricorrect, rep(1 / length(prior), length(prior)))
     if (isTRUE(all.equal(prior, as.numeric(prop.table(table(y)))))) {
       expect_equal(do.call(tfit, arg[-5])$priorweights, out)
     }
  }
})

test_that("'prior' moves the cutoff of each method except RF and RDA", {
  skip_on_cran()
  set.seed(1)
  y <- rep(c(0, 0, 0, 0, 1), 100)
  loadings <- c(5, -4, 3, 4, -5)
  x <- rnorm(500, mean = 2 * y) %*% t(loadings) + rnorm(2500, sd = 0.1)
  newx <- seq(-2, 5, by = 0.05) %*% t(loadings)
  param <- list(alpha = 0, lambda = c(0.001, 0.0001), gamma = 0.1, cost = 1, 
                ntree = 100, nodesize = 100, size = 1, decay = 0.1, 
                rda.alpha = 0, delta = 0, eta = 0.3, max.depth = 1, 
                subsample = 1, nrounds = 30)
  cutoffs <- sapply(list(NULL, c(0.5, 0.5), c(0.2, 0.8)), function(prior) {
               object <- tfit(x, factor(y), "pca", nfac = 1, prior = prior, 
                              method = allmethods, parameters = param)
               label <- predict(object, newdata = newx, type = "response")
               return(-2 + 7 * colMeans(label == 0))})
  rownames(cutoffs) <- allmethods
  hand <- 1 - log(c(1, 0.2 / 0.8, 0.2 / 0.8 * 0.2 / 0.8)) / 2
  for (name in c("PLR", "SVM", "NN", "GBM")) {
     expect_equal(cutoffs[name, ], hand, tolerance = 0.15, label = name)
  }
  for (name in c("RF", "RDA")) {
     expect_equal(diff(cutoffs[name, ]), c(0, 0), label = name)
     expect_equal(cutoffs[[name, 1]], hand[1], tolerance = 0.2, label = name)
  }
})

test_that("tunecpfa() warns when RF or RDA is used with other methods", {
  dat <- makedata("pca", nclass = 3)
  y <- list(binomial = factor((dat$y == 1) + 0), multinomial = dat$y, 
            gaussian = dat$ynum)
  run <- function(family, method) {
    tunecpfa(dat$x, y[[family]], model = "pca", nfac = 1:2, nfolds = 3, 
             method = method, family = family, parameters = params, 
             verbose = FALSE)
  }
  for (family in c("binomial", "multinomial")) {
     for (method in list(NULL, c("PLR", "RF"), c("rda", "gbm"), allmethods)) {
        expect_equal(countwarnings(run(family, method), "costwarning"), 1)
     }
     for (method in list("RF", "RDA", c("RF", "RDA"), ensmethods)) {
        expect_silent(run(family, method))
     }
  }
  methods <- c("SVM", "RDA", "RF", "NN")
  expect_warning(run("binomial", methods), "uniform priors: RF, RDA\\.")
  expect_warning(run("binomial", methods), "'prior': SVM, NN\\.")
  expect_silent(run("gaussian", regmethods))
})

test_that("tunecpfa() accepts a 'prior' with rounding error", {
  dat <- makedata("pca")
  out <- lapply(c(0, 1e-10), function(add) {
           tfit(dat$x, dat$y, "pca", prior = c(0.3, 0.7 + add))$priorweights})
  expect_equal(out[[2]], out[[1]])
})

test_that("tunecpfa() passes its settings to the function of each method", {
  dat <- makedata("pca", nclass = 3)
  ids <- (1:60)[-seq(3, 30, by = 3)]
  foldid <- rep(1:3, times = c(17, 17, 16))
  y <- list(binomial = factor((dat$y[ids] == "0") + 0), 
            multinomial = dat$y[ids], gaussian = dat$ynum[ids])
  for (family in names(y)) {
     known <- y[[family]]
     gauss <- (family == "gaussian")
     methods <- allmethods
     size <- 1
     prior <- tfit(dat$x[ids, ], known, "pca", family = family, 
                   foldid = foldid)$priorweights
     if (gauss == TRUE) {
       methods <- regmethods
       size <- var(known)
       known <- (known - mean(known)) / sd(known)
       prior <- list(weight = rep(1, 50))
     }
     grids <- with(params, list(
       PLR = data.frame(alpha), SVM = expand.grid(gamma, cost, 0.1), 
       RF = expand.grid(ntree, nodesize), NN = expand.grid(size, decay), 
       RDA = expand.grid(rda.alpha, delta), 
       GBM = expand.grid(eta, max.depth, subsample, nrounds)))
     settings <- list(
       PLR = list(alpha = params$alpha, weights = prior$weight), 
       SVM = list(svm.grid = grids$SVM, class.weights = prior$frac, 
                  scale = FALSE), 
       RF = list(rf.grid = grids$RF, classwt = prior$pricorrect), 
       NN = list(nn.grid = grids$NN, weights = prior$weight, linout = gauss, 
                 entropy = !(gauss), softmax = (family == "multinomial")), 
       RDA = list(rda.grid = grids$RDA, prior = prior$pricorrect), 
       GBM = list(gbm.grid = grids$GBM, weights = prior$weight))
     for (method in methods) {
        label <- paste(family, method)
        name <- tolower(method)
        object <- tfit(dat$x[ids, ], y[[family]], "pca", method = method, 
                       family = family, foldid = foldid)
        arg <- c(list(x = object$train.weights[[1]], y = known, nfolds = 3, 
                      foldid = foldid), settings[[method]])
        if (method == "RDA") {
          arg$y <- as.numeric(known) - 1
        } else {
          arg$family <- family
        }
        set.seed(10)
        hand <- quiet(do.call(paste0("kcv.", name), arg))
        expect_equal(object$kcv.error[[paste0("error.", name)]], 
                     hand$error * size, label = label)
        id <- hand[[grep("id$", names(hand))]]
        used <- tuning[[method]]
        param <- unlist(grids[[method]][id, ])[seq_along(used)]
        expect_equal(unlist(object$opt.param[used]), param, 
                     ignore_attr = TRUE, label = label)
        fit <- hand[[paste0(name, ".fit")]]
        values <- switch(method, PLR = "cvm", SVM = "coefs", RF = "predicted", 
                         NN = "wts", RDA = "centroids", GBM = NULL)
        if (!(is.null(values))) {
          expect_equal(object$opt.model[[1]][[which(allmethods == method)]]
                       [[values]], fit[[values]], label = label)
        }
     }
  }
})

passed <- 
  function(name, ...) 
{
    record <- list(function(...) {
                stop(errorCondition("passed", class = "passed", 
                                    arg = list(...)))})
    names(record) <- name
    do.call(local_mocked_bindings, c(record, .package = "cpfa", 
                                     .env = environment()))
    return(tryCatch(tfit(...), passed = function(e) e$arg))
}

test_that("tunecpfa() gives the same results for any order of parameters", {
  dat <- makedata("pca")
  values <- list(alpha = c(0, 0.5, 1), gamma = c(0.01, 0.1), cost = c(1, 4),
                 ntree = c(10, 20), nodesize = c(2, 5), size = 1:2, 
                 decay = c(0.1, 1), rda.alpha = c(0.1, 0.5), 
                 delta = c(0, 0.5), eta = c(0.1, 0.3), max.depth = 1:2, 
                 subsample = c(0.6, 0.9), nrounds = c(5, 10))
  one <- tfit(dat$x, dat$y, "pca", method = allmethods, parameters = values)
  two <- tfit(dat$x, dat$y, "pca", method = allmethods, 
              parameters = rev(lapply(values, rev)))
  expect_equal(two$opt.param, one$opt.param)
  expect_equal(two$kcv.error, one$kcv.error)
  values$epsilon <- c(0.1, 0.4)
  grids <- list(plr = values$alpha, svm = values[c("gamma", "cost", "epsilon")],
                rf = values[c("ntree", "nodesize")], 
                nn = values[c("size", "decay")], 
                rda = values[c("rda.alpha", "delta")],
                gbm = values[c("eta", "max.depth", "subsample", "nrounds")])
  for (name in names(grids)) {
     arg <- list(paste0("kcv.", name), dat$x, dat$y, "pca", method = name, 
                 parameters = lapply(values, rev))
     if (name == "svm") {arg[[3]] <- dat$ynum; arg$family <- "gaussian"}
     used <- do.call(passed, arg)
     if (name == "plr") {
       expect_equal(used$alpha, values$alpha)
     } else {
       expect_equal(used[[paste0(name, ".grid")]], expand.grid(grids[[name]]), 
                    ignore_attr = TRUE, label = name)
     }
  }
})

test_that("tunecpfa() works with two folds and with one observation per fold", {
  dat <- makedata("pca")
  grid <- expand.grid(params$gamma, params$cost)
  for (foldid in list(rep(c(1L, 1L, 2L, 2L), 15), 1:60)) {
     nfolds <- max(foldid)
     object <- tfit(dat$x, dat$y, "pca", method = "SVM", nfolds = nfolds, 
                    foldid = foldid)
     weights <- object$train.weights[[1]]
     hand <- matrix(0, nfolds, 4)
     for (i in 1:nfolds) {
        ids <- which(foldid == i)
        for (k in 1:4) {
           fit <- e1071::svm(weights[-ids, ], dat$y[-ids], gamma = grid[k, 1],
                             cost = grid[k, 2], scale = FALSE)
           pred <- predict(fit, weights[ids, , drop = FALSE])
           hand[i, k] <- mean(pred != dat$y[ids])
        }
     }
     expect_equal(object$kcv.error$error.svm, min(colMeans(hand)))
  }
  one <- tfit(dat$x, dat$y, "pca", method = "SVM", nfolds = 60)
  expect_equal(one$kcv.error, object$kcv.error)
})

test_that("tunecpfa() uses the default values listed in the help file", {
  dat <- makedata("pca")
  powers <- c(1, 2, 4, 8, 16, 32, 64)
  grids <- list(
    svm = expand.grid(c(0.00001, 0.01, 0.1, 1, 10, 100, 1000), powers, 0.1),
    rf = expand.grid(c(100, 200, 400, 600, 800, 1600, 3200), powers),
    nn = expand.grid(powers, c(0.001, 0.01, 0.1, 1, 2, 4, 8, 16)),
    rda = expand.grid(seq(0, 0.999, length.out = 6), c(0, 0.1, 1, 2, 3, 4)), 
    gbm = expand.grid(c(0.1, 0.3, 0.5, 0.7, 0.9), 1:4, 
                      c(0.6, 0.7, 0.8, 0.9), c(100, 200, 300, 500)))
  for (name in names(grids)) {
     arg <- passed(paste0("kcv.", name), dat$x, dat$y, "pca", 
                   method = name, parameters = list())
     expect_equal(arg[[paste0(name, ".grid")]], grids[[name]], label = name)
  }
  arg <- passed("kcv.plr", dat$x, dat$y, "pca", parameters = list())
  expect_equal(arg$alpha, seq(0, 1, length.out = 6))
  expect_null(arg$lambda)
  arg <- passed("kcv.svm", dat$x, dat$ynum, "pca", method = "SVM", 
                family = "gaussian", parameters = list())
  expect_equal(arg$svm.grid, grids$svm)
})

test_that("tunecpfa() reports the time used by each method", {
  Sys.sleep(0.8)
  for (model in c("parafac", "parafac2", "pca")) {
     dat <- makedata(model)
     start <- proc.time()[3]
     object <- tfit(dat$x, dat$y, model, method = allmethods)
     total <- proc.time()[3] - start
     times <- unlist(object$est.time[, -1])
     expect_true(all(times >= 0))
     expect_lt(sum(times), total + 0.5)
  }
})

test_that("tunecpfa() fits repeated values once and drops RDA if needed", {
  dat <- makedata()
  object <- tfit(dat$x, dat$y, nfac = c(2, 1, 2), method = c("plr", "PLR"))
  expect_equal(object$opt.param$nfac, 1:2)
  expect_equal(object$method, 1)
  expect_warning(object <- tfit(dat$x, dat$ynum, family = "gaussian", 
                                method = c("PLR", "RDA")), "'RDA' was ignored")
  expect_equal(object$method, 1)
})

test_that("tunecpfa() handles a class without observations (bug 27)", {
  dat <- makedata()
  y <- factor(rep(0:1, 30), levels = 0:2)
  for (method in list("PLR", "SVM", "RF", "RDA", c("PLR", "NN"))) {
     expect_error(tfit(dat$x, y, method = method, family = "multinomial"), 
                  "no observations.*'stratify' to TRUE")
  }
  object <- tfit(dat$x, y, method = c("NN", "GBM"), family = "multinomial")
  prob <- predict(object, type = "prob")
  expect_equal(sapply(prob, ncol), c(3, 3), ignore_attr = TRUE)
})

test_that("random folds do not leave out a rare class (bug 81)", {
  dat <- makedata("pca")
  y <- factor(rep(0:1, c(56, 4)))
  few <- lapply(params, function(value) value[1])
  remain <- function(seed) {
    set.seed(seed)
    foldid <- sample(rep(1:3, length.out = 60))
    return(4 - max(table(foldid[57:60])))
  }
  remain <- sapply(1:200, remain)
  seeds <- list(PLR = which(remain == 1)[1:2], 
                SVM = which(remain == 0)[1], RF = which(remain == 0)[1], 
                RDA = which(remain == 0)[1])
  for (method in names(seeds)) {
     for (seed in seeds[[method]]) {
        set.seed(seed)
        object <- quiet(tunecpfa(dat$x, y, model = "pca", nfac = 2, 
                                 nfolds = 3, method = method, 
                                 family = "binomial", parameters = few, 
                                 verbose = FALSE))
        name <- paste0("error.", tolower(method))
        expect_true(is.finite(object$kcv.error[[name]]), label = method)
     }
  }
  for (nclass in 2:3) {
     y <- factor(rep(1:nclass - 1, length.out = 60))
     family <- c("binomial", "multinomial")[nclass - 1]
     foldid <- rep(1:3, each = 20)
     foldid[y == 1] <- 1
     for (method in allmethods) {
        run <- function() {
          tfit(dat$x, y, "pca", method = method, family = family, 
               foldid = foldid, parameters = few)
        }
        if ((method %in% c("NN", "GBM")) || 
            ((method == "SVM") && (nclass == 3))) {
          expect_s3_class(run(), "tunecpfa")
        } else {
          expect_error(run(), "too few observations", label = method)
        }
     }
  }
  y <- factor(rep(0:2, c(58, 1, 1)))
  same <- function(seed) {
    set.seed(seed)
    foldid <- sample(rep(1:2, length.out = 60))
    return(foldid[59] == foldid[60])
  }
  set.seed(which(sapply(1:50, same))[1])
  object <- quiet(tunecpfa(dat$x, y, model = "pca", nfac = 2, nfolds = 2, 
                           method = "SVM", family = "multinomial", 
                           parameters = few, verbose = FALSE))
  expect_true(is.finite(object$kcv.error$error.svm))
  expect_error(tfit(dat$x, y, "pca", method = "SVM", family = "multinomial", 
                    foldid = rep(1:3, each = 20), parameters = few), 
               "too few observations")
})

test_that("a numeric response can have few different values", {
  dat <- makedata("pca")
  y <- replace(numeric(60), 1:2, 1:2)
  few <- lapply(params, function(value) value[1])
  same <- function(seed) {
    set.seed(seed)
    foldid <- sample(rep(1:3, length.out = 60))
    return(foldid[1] == foldid[2])
  }
  set.seed(which(sapply(1:50, same))[1])
  object <- quiet(tunecpfa(dat$x, y, model = "pca", nfac = 2, nfolds = 3, 
                           method = "PLR", family = "gaussian", 
                           parameters = few, verbose = FALSE))
  expect_true(is.finite(object$kcv.error$error.plr))
  foldid <- replace(rep(1:3, 20), 1:2, 1)
  run <- function(method) {
    tfit(dat$x, y, "pca", method = method, family = "gaussian", 
         foldid = foldid, parameters = few)
  }
  expect_error(run("PLR"), "only one value")
  for (method in c("SVM", "RF", "NN", "GBM")) {
     pred <- predict(suppressWarnings(run(method)), dat$x, type = "response")
     expect_true(all(is.finite(pred[[1]])), label = method)
  }
})

test_that("tunecpfa() warns about Parafac2 weights with arbitrary signs", {
  dat <- makedata("parafac2")
  expect_warning(tfit(dat$x, dat$y, "parafac2", const = rep("uncons", 3)),
                 class = "signwarning")
  expect_silent(tfit(dat$x, dat$y, "parafac2"))
})

test_that("tunecpfa() rejects invalid input", {
  dat <- makedata()
  x <- dat$x; y <- dat$y
  bad <- list(
    list("must be of class 'list'", parameters = 3),
    list("does not contain any", parameters = list(k = 3)),
    list("duplicate", parameters = list(alpha = 1, alpha = 0)),
    list("one or more values", parameters = list(alpha = 1, k = 3)),
    list("'model' not specified", model = "tucker"),
    list("'model' not specified", model = c("parafac", "tucker")),
    list("'x' cannot contain missing", x = replace(x, 1, NA)),
    list("'x' cannot contain NaN or Inf", x = replace(x, 1, Inf)),
    list("'x' must be numeric", x = replace(x, 1, "a")),
    list("'x' cannot be constant", x = x * 0),
    list("'cmode' must be 1, 2, or 3", cmode = 5),
    list("cannot be of class 'matrix'", x = x[, , 1]),
    list("cannot be of class 'list'", x = list(x)),
    list("Length of 'y' must match", y = y[-1]),
    list("must contain only integers", nfac = 1.5),
    list("must contain only integers", nfac = c(1, 1.5)),
    list("'nfac' must contain only finite", nfac = c(1, NA)),
    list("'nfac' must contain only finite", nfac = Inf),
    list("'nfac' must contain at least one", nfac = numeric(0)),
    list("'cmode' must contain only a single", cmode = 2:3),
    list("'cmode' must contain only a single", cmode = numeric(0)),
    list("'cmode' must be a finite", cmode = NA_real_),
    list("'nfolds' must contain only a single", nfolds = 2:3),
    list("'nfolds' must be a finite", nfolds = NA_real_),
    list("'verbose' cannot be NA", verbose = NA),
    list("'prior' must contain only finite", prior = c(0.5, NA)),
    list("greater than zero", nfac = 0),
    list("greater than zero", nfac = c(2, 0)),
    list("'nfac' must be of class", nfac = "2"),
    list("equal to or greater", nfolds = 1),
    list("equal to or less", nfolds = 61),
    list("'z' must be of class 'matrix'", z = data.frame(1:60)),
    list("'z' must be numeric", z = matrix(as.character(1:60))),
    list("'z' must be numeric", z = matrix(1:60 + 1i)),
    list("rows equal to", z = matrix(rnorm(59))),
    list("non-zero variance", z = matrix(1, 60, 1)),
    list("non-zero variance", z = cbind(1:60, 1)),
    list("'z' cannot contain missing", z = matrix(c(NA, rnorm(59)))),
    list("must match number", foldid = 1:3),
    list("must be of class integer", foldid = rep(c("1", "2", "3"), 20)),
    list("contain only integers", foldid = rep(c(1, 2, 2.5), 20)),
    list("cannot contain missing", foldid = c(NA, rep(1:3, 20)[-1])),
    list("two or more folds", foldid = rep(1L, 60)),
    list("'nfolds' must be of class", nfolds = "3"),
    list("'z' cannot contain NaN or Inf", z = matrix(c(Inf, 1:59))),
    list("'z' cannot contain NaN or Inf", z = matrix(c(NaN, 1:59))),
    list("equal \\s+to nfolds", foldid = rep(1:4, 15)),
    list("from 1 to 'nfolds'", foldid = rep(0:2, 20)),
    list("is not valid", method = "LDA"),
    list("'verbose' must be of class", verbose = "no"),
    list("sum to one", prior = c(0.5, 0.6)),
    list("only positive numbers", prior = c(0, 1)),
    list("two values", prior = c(0.2, 0.3, 0.5)),
    list("'compscale' must be of class", compscale = 1),
    list("'parallel' must be of class", parallel = 1))
  for (arg in bad) {
     call <- list(x = x, y = y, model = "parafac", nfac = 1, nfolds = 3, 
                  method = "PLR", family = "binomial", verbose = FALSE)
     call[names(arg[-1])] <- arg[-1]
     expect_error(do.call(tunecpfa, call), arg[[1]], label = arg[[1]])
  }
  dat <- makedata("pca")
  expect_error(tfit(dat$x, y, "pca", nfac = 12), "greater than 11")
  expect_error(tfit(dat$x, y, "pca", nfac = c(2, 12)), "greater than 11")
  expect_error(tfit(dat$x[1:8, ], y[1:8], "pca", nfac = 8), "greater than 7")
  expect_error(tfit(dat$x, y, "pca", cmode = 3), "must be 1 or 2")
  expect_error(tfit(dat$x, y, "pca", cmode = 1:2), "only a single value")
  expect_error(tfit(as.data.frame(dat$x), y, "pca"), "of class 'list'")
  expect_error(tfit(1:60, y, "pca"), "cannot be of a different class")
  for (method in allmethods) {
     expect_error(tfit(dat$x * 0 + 3, y, "pca", method = method), 
                  "'x' cannot be constant")
  }
  x <- lapply(makedata("parafac2")$x, function(m) m * 0)
  expect_error(tfit(x, y, "parafac2"), "'x' cannot be constant")
  for (model in c("parafac", "parafac2")) {
     dat <- makedata(model)
     small <- dat$x
     if (is.list(small)) {
       small <- lapply(small, function(m) 1e-13 * m)
     } else {
       small <- 1e-13 * small
     }
     expect_error(tfit(small, dat$y, model), "too close to zero")
     expect_no_error(tfit(small, dat$y, model, ctol = 1e-8))
  }
  dat <- makedata("pca")
  expect_no_error(tfit(1e-13 * dat$x, dat$y, "pca"))
})

test_that("tunecpfa() rejects invalid tuning parameters", {
  dat <- makedata("pca")
  bad <- list(PLR = list(alpha = c(0.5, -0.1, 1.1)), 
              SVM = list(gamma = c(1, -0.1)), SVM = list(cost = c(1, 0)), 
              RF = list(ntree = c(5, 0, 2.5)), 
              RF = list(nodesize = c(5, 0, 1.5)), 
              NN = list(size = c(2, 0, 1.5)), 
              NN = list(decay = c(1, -0.1)), 
              RDA = list(rda.alpha = c(0.5, -0.1, 1)), 
              RDA = list(delta = c(1, -0.1)), 
              GBM = list(eta = c(0.5, 0, 1)), 
              GBM = list(max.depth = c(2, 0, 1.5)), 
              GBM = list(subsample = c(0.5, 0, 1.1)), 
              GBM = list(nrounds = c(9, 0, 1.5)))
  unchecked <- function(...) stop("input was not checked")
  local_mocked_bindings(kcv.plr = unchecked, kcv.svm = unchecked, 
                        kcv.rf = unchecked, kcv.nn = unchecked, 
                        kcv.rda = unchecked, kcv.gbm = unchecked, 
                        .package = "cpfa")
  for (i in seq_along(bad)) {
     name <- names(bad[[i]])
     values <- bad[[i]][[1]]
     tried <- c(lapply(c(values[-1], NA, NaN, Inf), 
                       function(v) c(values[1], v)), 
                as.list(values[-1]), as.character(values[1]), 
                list(numeric(0)))
     for (value in tried) {
        expect_error(tfit(dat$x, dat$y, "pca", method = names(bad)[i], 
                          parameters = setNames(list(value), name)), 
                     paste0("'", name, "'"), 
                     label = paste(name, "=", paste(value, collapse = ", ")))
     }
     expect_error(tfit(dat$x, dat$y, "pca", method = names(bad)[i], 
                       parameters = setNames(list(values[1]), name)), 
                  "input was not checked")
  }
  for (value in list(0.5, c(0.5, 0.5), c(0.5, -0.1), -1, "1", c(0.5, NA), 
                     c(0.5, NaN), c(0.5, Inf), numeric(0))) {
     expect_error(tfit(dat$x, dat$y, "pca", parameters = list(lambda = value)), 
                  "'lambda'", label = paste("lambda =", deparse(value)))
  }
  for (value in list(-1, c(1, -1), "1", NA, c(1, Inf), numeric(0))) {
     expect_error(tfit(dat$x, dat$ynum, "pca", method = "SVM", 
                       family = "gaussian", 
                       parameters = list(epsilon = value)), "'epsilon'")
  }
  good <- list(PLR = list(alpha = 0:1, lambda = 0:1), SVM = list(gamma = 0), 
               RF = list(ntree = 1, nodesize = 1), 
               NN = list(size = 1, decay = 0), 
               RDA = list(rda.alpha = 0, delta = 0), 
               GBM = list(max.depth = 1, subsample = 1, nrounds = 1))
  for (method in names(good)) {
     expect_error(tfit(dat$x, dat$y, "pca", method = method, 
                       parameters = good[[method]]), "input was not checked")
  }
  expect_error(tfit(dat$x, dat$ynum, "pca", method = "SVM", 
                    family = "gaussian", parameters = list(epsilon = 0)), 
               "input was not checked")
})

test_that("fold IDs can be of class integer or numeric", {
  dat <- makedata("pca")
  ids <- rep(1:3, 20)
  methods <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM")
  objects <- lapply(list(ids, as.numeric(ids)), function(foldid) {
               tfit(dat$x, dat$y, "pca", method = methods, foldid = foldid)})
  same <- c("opt.param", "kcv.error")
  expect_false(anyNA(objects[[1]]$kcv.error))
  expect_equal(objects[[2]][same], objects[[1]][same])
})

test_that("an ordered factor gives the same results (bug 79)", {
  same <- c("opt.param", "kcv.error", "train.weights", "y")
  for (family in c("binomial", "multinomial")) {
     dat <- makedata("pca", nclass = 2 + (family == "multinomial"))
     y <- list(dat$y, factor(dat$y, ordered = TRUE))
     objects <- lapply(y, function(labels) {
                  tfit(dat$x, labels, "pca", method = allmethods, 
                       family = family)})
     expect_false(anyNA(objects[[1]]$kcv.error))
     expect_equal(objects[[2]][same], objects[[1]][same])
  }
})

test_that("a single value of 'lambda' can be used with two folds", {
  dat <- makedata("pca")
  object <- tfit(dat$x, dat$y, "pca", nfolds = 2, 
                 parameters = list(alpha = 0.5, lambda = 0.1))
  expect_equal(object$opt.param$lambda, 0.1)
  x <- plain(object$train.weights[[1]])
  fit <- glmnet::glmnet(x, dat$y, family = "binomial", alpha = 0.5, 
                        lambda = 0.1, standardize = FALSE)
  hand <- predict(fit, x, type = "response")
  expect_equal(predict(object, dat$x, type = "prob")[[1]], as.numeric(hand))
})

test_that("weights that a component model does not have are NULL", {
  for (model in c("parafac", "parafac2", "pca")) {
     for (modes in 3:4) {
        if ((model == "pca") && (modes == 4)) {next}
        object <- tuned("binomial", model, modes)$object
        label <- paste(model, modes)
        expect_equal(is.null(object$Cweights), modes == 3, label = label)
        expect_equal(is.null(object$Phi), model != "parafac2", label = label)
        expect_equal(is.null(object$Bweights), model == "pca", label = label)
     }
  }
})

test_that("print() shows models, methods, errors, and times", {
  set.seed(1)
  for (family in c("binomial", "gaussian")) {
     object <- tuned(family)$object
     object$est.time[, -1] <- runif(2 * (ncol(object$est.time) - 1))
     methods <- allmethods
     titles <- c("Classification", "Misclassification")
     digits <- round
     if (family == "gaussian") {
       methods <- regmethods
       titles <- c("Regression", "Mean Squared")
       digits <- signif
     }
     hand <- c("Component Models Fit:", 
               paste0("3-way PARAFAC with ", 1:2, " component(s) and ", 
                      "constraint(s): uncons-uncons-uncons"), 
               paste(titles[1], "Methods Tuned:"), methods, 
               paste("KCV", titles[2], "Error (est. time in seconds)"), 
               "by Model and Method:")
     for (w in 1:2) {
        names <- tolower(methods)
        error <- unlist(object$kcv.error[w, paste0("error.", names)])
        time <- unlist(object$est.time[w, paste0("time.", names)])
        hand <- c(hand, paste0("PARAFAC with ", w, " component(s):"), 
                  paste0(methods, ": Error = ", digits(error, 4), " (", 
                         round(time, 4), ")"))
     }
     lines <- capture.output(out <- withVisible(print(object)))
     lines <- gsub("\\s+", " ", trimws(lines))
     expect_equal(lines[lines != ""], hand)
     expect_false(out$visible)
     expect_identical(out$value, object)
  }
  expect_error(print.tunecpfa(1), "must be of class 'tunecpfa'")
})

test_that("tunecpfa() uses unrotated loadings unless 'pcarot' is provided", {
  dat <- makedata("pca")
  for (pcarot in list(NULL, c("unrotated", "varimax"), "Unrotated")) {
     object <- tfit(dat$x, dat$y, "pca", pcarot = pcarot)
     expect_equal(object$const, "unrotated")
     expect_equal(abs(object$Aweights[[1]]), 
                  abs(prcomp(dat$x)$rotation[, 1:2]), ignore_attr = TRUE)
  }
  expect_equal(tfit(dat$x, dat$y, "pca", pcarot = "Varimax")$const, "varimax")
  for (pcarot in list("varmax", c("varimax", "other"), NA, 1, character(0))) {
     expect_error(tfit(dat$x, dat$y, "pca", pcarot = pcarot), 
                  "'pcarot' must be either", label = deparse(pcarot))
  }
  dat <- makedata()
  expect_equal(tfit(dat$x, dat$y, pcarot = "varmax")$Bweights, 
               tfit(dat$x, dat$y)$Bweights)
})

test_that("tunecpfa() prints progress only when 'verbose' is TRUE", {
  dat <- makedata("pca")
  expect_output(tfit(dat$x, dat$y, "pca", verbose = TRUE), "method = plr")
  expect_silent(tfit(dat$x, dat$y, "pca", method = allmethods))
  expect_silent(tfit(dat$x, dat$ynum, "pca", method = regmethods, 
                     family = "gaussian"))
})

test_that("tunecpfa() warns when the component model ended abnormally", {
  dat <- makepositive()
  expect_warning(
    object <- tfit(dat$x[, , 1:45], dat$y[1:45], nfac = c(1, 7), nstart = 1, 
                   const = rep("nonneg", 3), method = allmethods), 
    class = "flagwarning")
  expect_equal(object$cflag["fac.7"], c(fac.7 = 2))
  expect_lt(object$cflag["fac.1"], 2)
  constant <- is.infinite(object$sscales[[2]])
  expect_true(any(constant))
  expect_true(all(object$train.weights[[2]][, constant] == 0))
  out <- predict(object, dat$x[, , 46:60], type = "classify.weights")[[2]]
  expect_true(all(out[, constant] == 0))
  expect_true(all(is.finite(out)))
  prob <- predict(object, dat$x[, , 46:60], type = "prob")
  expect_true(all(is.finite(unlist(prob))))
  expect_true(all(tuned()$object$cflag < 2))
})

test_that("tunecpfa() works for each model that ended abnormally", {
  z <- matrix(rnorm(60, 3))
  for (model in c("parafac", "parafac2")) {
     arg <- list(abnormal(model))
     names(arg) <- model
     do.call(local_mocked_bindings, c(arg, list(.package = "cpfa")))
     for (modes in 3:4) {
        dat <- makedata(model, modes)
        for (added in list(NULL, z)) {
           expect_warning(object <- tfit(dat$x, dat$y, model, nfac = 1:2, 
                                         modes = modes, z = added), 
                          class = "flagwarning")
           expect_equal(object$cflag["fac.2"], c(fac.2 = 2))
           expect_lt(object$cflag["fac.1"], 2)
           features <- object$train.weights[[2]]
           expect_true(all(features[, 2] == 0))
           expect_equal(apply(features[, -2, drop = FALSE], 2, sd), 
                        rep(1, 1 + length(added) / 60), ignore_attr = TRUE)
           expect_equal(which(is.infinite(object$sscales[[2]])), 2, 
                        ignore_attr = TRUE)
        }
     }
  }
})

test_that("a principal component with a much smaller variance is used", {
  dat <- makedata("pca")
  set.seed(1)
  x <- cbind(1e9 * rnorm(60), dat$x)
  object <- tfit(x, dat$y, "pca")
  hand <- scale(prcomp(x)$x[, 1:2])
  expect_equal(abs(object$train.weights[[1]]), abs(hand), ignore_attr = TRUE, 
               tolerance = 1e-5)
  expect_lt(object$kcv.error$error.plr, 0.4)
})

test_that("a principal component without variance is set to zero", {
  dat <- makedata("pca")
  x <- cbind(dat$x, rowSums(dat$x))
  object <- tfit(x[1:45, ], dat$y[1:45], "pca", nfac = 12, 
                 method = c("PLR", "SVM", "RF", "RDA"))
  expect_equal(which(is.infinite(object$sscales[[1]])), 12)
  expect_true(all(object$train.weights[[1]][, 12] == 0))
})