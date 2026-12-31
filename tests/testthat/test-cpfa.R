test_that("cpfa() repeats tuning and prediction for each split", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     dat <- makedata(nclass = 2 + (family == "multinomial"))
     y <- dat$y
     methods <- c("PLR", "SVM", "RF")
     if (family == "gaussian") {y <- dat$ynum}
     object <- splits(dat$x, y, method = methods, family = family, 
                      seeds = c(11, 12, 13))
     expect_s3_class(object, "wrapcpfa")
     for (i in 1:3) {
        set.seed(10 + i)
        train <- sample.int(60, size = 42)
        expect_equal(object$trainIDs[[i]], train)
        expect_equal(object$testIDs[[i]], setdiff(1:60, train))
        fit <- quiet(
                 tunecpfa(dat$x[, , train], y[train], model = "parafac", 
                          nfac = 1:2, nfolds = 3, method = methods, 
                          family = family, parameters = params, nstart = 2, 
                          verbose = FALSE, const = constraint("parafac")))
        pred <- predict(fit, dat$x[, , -train], type = "response")
        if (family == "gaussian") {
          hand <- rpm.all(pred, y[-train])
        } else {
          hand <- cpm.all(pred, as.numeric(y[-train]) - 1, 
                          level = levels(y))$cpms
        }
        expect_equal(object$measure[, , i], as.matrix(hand))
        expect_equal(object$opt.tune[[i]], fit$opt.param)
     }
     expect_equal(unlist(object$mean.opt.tune), 
                  rowMeans(sapply(object$opt.tune, unlist)))
  }
})

test_that("cpfa() stores the same weights that it uses for predictions", {
  skip_on_cran()
  for (modes in 3:4) {
     dat <- makedata("parafac2", modes)
     object <- splits(dat$x, dat$y, "parafac2", nrep = 2, modes = modes, 
                      method = c("PLR", "SVM"))
     for (i in 1:2) {
        ids <- object$testIDs[[i]]
        newx <- subobs(dat$x, ids)
        weights <- predict(refit(object, i), newx, type = "classify.weights")
        label <- predict(refit(object, i), newx, type = "response")
        hand <- cpm.all(label, as.numeric(dat$y[ids]) - 1, level = 0:1)$cpms
        expect_equal(object$predweights[[i]], weights, tolerance = 1e-12)
        expect_equal(object$measure[, , i], as.matrix(hand))
     }
  }
})

test_that("lists of training weights have one element for each split", {
  present <- list(parafac = c(TRUE, TRUE, FALSE, FALSE, TRUE), 
                  parafac2 = c(TRUE, TRUE, FALSE, TRUE, TRUE), 
                  pca = c(TRUE, FALSE, FALSE, FALSE, TRUE))
  for (model in names(present)) {
     weights <- replicated("binomial", model)$train.weights
     expect_named(weights, c("Atrain.weights", "Btrain.weights", 
                             "Ctrain.weights", "Phitrain", 
                             "Classtrain.weights"))
     expect_equal(lengths(weights), rep(3, 5), ignore_attr = TRUE)
     for (i in 1:3) {
        found <- !(sapply(weights, function(w) is.null(w[[i]])))
        expect_equal(found, present[[model]], label = model, 
                     ignore_attr = TRUE)
     }
  }
})

test_that("cpfa() returns the mean, median, and standard deviation", {
  dat <- makedata()
  one <- splits(dat$x, dat$y, method = c("PLR", "NN"))
  two <- splits(dat$x, dat$y, method = c("PLR", "NN"), 
                type.out = "descriptives")
  expect_null(one$descriptive)
  expect_null(two$measure)
  arg <- list(x = dat$x, y = dat$y, method = c("PLR", "NN"), align = TRUE)
  arg["type.out"] <- list(c("measures", "descriptives"))
  three <- do.call(splits, arg)
  expect_equal(three$descriptive, two$descriptive)
  expect_true(three$aligned)
  expect_false(one$aligned)
  expect_false(two$aligned)
  expect_equal(two$descriptive$mean, apply(one$measure, 1:2, mean))
  expect_equal(two$descriptive$median, apply(one$measure, 1:2, median))
  expect_equal(two$descriptive$sd, apply(one$measure, 1:2, sd))
  one <- splits(dat$x, dat$y, ratio = 0.97, nrep = 10)
  nmiss <- sum(is.na(one$measure["fac.1plr", "tpr", ]))
  expect_true(nmiss %in% 1:7)
  two <- splits(dat$x, dat$y, ratio = 0.97, nrep = 10, 
                type.out = "descriptives")
  for (name in c("mean", "median", "sd")) {
     expect_equal(two$descriptive[[name]][, "tpr"], 
                  apply(one$measure[, "tpr", ], 1, name, na.rm = TRUE))
  }
  expect_equal(colnames(two$descriptive$mean), 
               c("err", "acc", "tpr", "fpr", "tnr", "fnr", "ppv", "npv", 
                 "fdr", "fom", "fs"))
})

test_that("direct calls to other packages reproduce the measures", {
  settings <- list(c("parafac", "binomial"), c("parafac", "multinomial"), 
                   c("parafac", "gaussian"), c("parafac2", "binomial"), 
                   c("parafac2", "gaussian"), c("pca", "multinomial"))
  for (s in settings) {
     dat <- makedata(s[1], nclass = 2 + (s[2] == "multinomial"))
     y <- dat$y
     methods <- allmethods
     if (s[2] == "gaussian") {
       y <- dat$ynum
       methods <- regmethods
     }
     object <- splits(dat$x, y, s[1], method = methods, family = s[2])
     expect_equal(dim(object$measure)[c(1, 3)], c(2 * length(methods), 3))
     for (i in 1:3) {
        known <- y[object$testIDs[[i]]]
        pred <- directall(object, i)
        expect_named(pred, rownames(object$measure))
        for (row in names(pred)) {
           if (s[2] == "gaussian") {
             expect_equal(object$measure[row, "mse", i], label = row, 
                          mean((known - pred[[row]])^2))
           } else {
             expect_equal(object$measure[row, "acc", i], label = row, 
                          mean(aslabel(pred[[row]]) == as.character(known)))
           }
        }
     }
  }
})

test_that("cpfa() warns once when RF or RDA is used with other methods", {
  dat <- makedata("pca")
  run <- function(method, y = dat$y, family = "binomial") {
    countwarnings(cpfa(dat$x, y, model = "pca", nfac = 1:2, nrep = 3, 
                       ratio = 0.7, nfolds = 3, method = method, 
                       family = family, parameters = params, verbose = FALSE), 
                  "costwarning")
  }
  expect_equal(run(c("PLR", "RF")), 1)
  expect_equal(run(c("RDA", "GBM", "RF")), 1)
  expect_equal(run(c("RF", "RDA")), 0)
  expect_equal(run(c("PLR", "NN")), 0)
  expect_equal(run(c("PLR", "RF"), dat$ynum, "gaussian"), 0)
})

test_that("performance is close to its known value for simulated data", {
  set.seed(1)
  nobs <- 2000
  loadings <- c(5, -4, 3, 4, -5)
  y <- rep(0:1, length.out = nobs)
  score <- rnorm(nobs, mean = 2 * y)
  x <- score %*% t(loadings) + rnorm(5 * nobs, sd = 0.1)
  param <- list(alpha = 0, lambda = c(0.001, 0.0001), size = 2, decay = 0.1)
  object <- splits(x, factor(y), "pca", nfac = 1, method = c("PLR", "NN"), 
                   nrep = 2, ratio = 0.5, parameters = param)
  out <- enscpfa(object)$descriptive$mean
  expect_equal(rownames(out), c("fac.1plr", "fac.1nn", "fac.1ens"))
  expect_equal(out[, c("acc", "tpr", "tnr")], matrix(pnorm(1), 3, 3), 
               tolerance = 0.05, ignore_attr = TRUE)
  expect_equal(out[, "auc"], rep(pnorm(sqrt(2)), 3), tolerance = 0.03, 
               ignore_attr = TRUE)
  brier <- integrate(function(v) {
             p <- plogis(2 * v - 2)
             return(p * (1 - p) * (dnorm(v) + dnorm(v - 2)) / 2)}, -9, 11)
  expect_equal(out[, "brier"] / brier$value, rep(1, 3), tolerance = 0.15, 
               ignore_attr = TRUE)
  y <- 30 + 5 * (0.8 * scale(score)[, 1] + 0.6 * rnorm(nobs))
  object <- splits(x, y, "pca", nfac = 1, method = c("PLR", "NN"), nrep = 2, 
                   ratio = 0.5, parameters = param, family = "gaussian")
  out <- enscpfa(object)$descriptive$mean
  expect_equal(out[, "rsq"], rep(0.64, 3), tolerance = 0.1, 
               ignore_attr = TRUE)
  expect_equal(out[, "cor"], rep(0.8, 3), tolerance = 0.05, 
               ignore_attr = TRUE)
  expect_equal(out[, "rmse"], rep(3, 3), tolerance = 0.1, 
               ignore_attr = TRUE)
})

test_that("cpfa() gives the same results for the same seeds", {
  dat <- makedata("pca")
  one <- splits(dat$x, dat$y, "pca", method = allmethods, seeds = 4:6)
  set.seed(99)
  two <- splits(dat$x, dat$y, "pca", method = allmethods, seeds = 4:6)
  expect_identical(one$measure, two$measure)
  expect_identical(one$opt.tune, two$opt.tune)
})

test_that("stratified splits contain each class in proportion", {
  x <- makedata("pca")$x
  y <- factor(rep(0:2, times = c(30, 18, 12)))
  object <- splits(x, y, "pca", family = "multinomial", stratify = TRUE)
  for (i in 1:3) {
     ids <- object$trainIDs[[i]]
     expect_equal(as.numeric(table(y[ids])), ceiling(c(30, 18, 12) * 0.7))
     expect_equal(sort(c(ids, object$testIDs[[i]])), 1:60)
  }
  object <- splits(x, y, "pca", family = "multinomial", stratify = TRUE, 
                   ratio = 0.95, foldid = rep(list(rep(1:3, 19)), 3))
  expect_equal(as.numeric(table(y[object$testIDs[[1]]])), c(1, 1, 1))
  rare <- factor(rep(0:2, times = c(29, 29, 2)))
  object <- splits(x, rare, "pca", method = "NN", family = "multinomial", 
                   stratify = TRUE, 
                   foldid = rep(list(rep(1:3, length.out = 43)), 3))
  expect_equal(as.numeric(table(rare[object$trainIDs[[1]]])), c(21, 21, 1))
  expect_warning(splits(x, rnorm(60), "pca", family = "gaussian", 
                        stratify = TRUE), "'stratify' is ignored")
})

test_that("rounding error does not change the size of the training set", {
  dat <- makedata("pca", nobs = 200)
  for (stratify in c(FALSE, TRUE)) {
     object <- splits(dat$x, dat$y, "pca", nfac = 1, nrep = 1, ratio = 0.55, 
                      stratify = stratify)
     expect_length(object$trainIDs[[1]], 110)
     expect_length(object$testIDs[[1]], 90)
  }
})

test_that("cpfa() works with one test observation (bug 12)", {
  for (s in list(c("parafac", 3), c("parafac", 4), c("parafac2", 3), 
                 c("parafac2", 4), c("pca", 2))) {
     modes <- as.numeric(s[2])
     dat <- makedata(s[1], modes, nobs = 30)
     object <- splits(dat$x, dat$y, s[1], nfac = 2, ratio = 0.95, nrep = 2, 
                      modes = modes)
     expect_length(object$testIDs[[1]], 1)
     expect_true(all(object$measure[, "acc", ] %in% 0:1))
  }
})

test_that("cpfa() works if test observations are all zero (bug 97)", {
  for (model in c("parafac", "parafac2")) {
     dat <- makedata(model, nobs = 30)
     x <- dat$x
     for (k in 11:30) {
        if (is.list(x)) {x[[k]] <- 0 * x[[k]]} else {x[, , k] <- 0}
     }
     object <- splits(x, dat$y, model, nfac = 1, ratio = 29 / 30, 
                      seeds = 1:3)
     expect_true(any(unlist(object$testIDs) > 10))
     expect_true(all(object$measure[, "acc", ] %in% 0:1))
  }
})

test_that("cpfa() accepts an ordered factor (bug 79)", {
  dat <- makedata("pca")
  y <- list(dat$y, factor(dat$y, ordered = TRUE))
  objects <- lapply(y, function(labels) {
               splits(dat$x, labels, "pca", method = c("SVM", "RF"))})
  same <- c("measure", "predweights", "y")
  expect_equal(objects[[2]][same], objects[[1]][same])
})

test_that("cpfa() accepts folds and features for each observation", {
  dat <- makedata("pca")
  z <- matrix(rnorm(60), dimnames = list(NULL, "age"))
  foldid <- lapply(1:3, function(i) rep(1:3, 14))
  object <- splits(dat$x, dat$y, "pca", method = c("PLR", "RF"), z = z, 
                   foldid = foldid)
  expect_equal(sapply(object$predweights[[1]], ncol), 2:3, 
               ignore_attr = TRUE)
  ids <- object$trainIDs[[2]]
  expect_equal(as.numeric(object$predweights[[2]][[1]][, 2]), 
               as.numeric(scale(z[-ids, , drop = FALSE], mean(z[ids, ]), 
                                sd(z[ids, ]))))
  rare <- matrix(replace(numeric(60), object$testIDs[[1]][1], 1))
  expect_error(splits(dat$x, dat$y, "pca", z = rare), "constant in a train")
  expect_error(splits(dat$x, factor(rare), "pca"), "two unique.*'stratify' to")
  expect_error(splits(dat$x, dat$y, "pca", foldid = foldid[1:2]), "length")
  expect_error(splits(dat$x, dat$y, "pca", foldid = 1:3), "class 'list'")
  foldid[[1]] <- 1:3
  expect_error(splits(dat$x, dat$y, "pca", foldid = foldid), "training obs")
})

test_that("cpfa() output records settings", {
  dat <- makedata()
  object <- splits(aperm(dat$x, c(3, 1, 2)), dat$y, cmode = 1, 
                   family = "bin", method = c("rf", "plr", "RF"), 
                   nfac = c(2, 1, 2))
  expect_equal(object$family, "binomial")
  expect_equal(object$method, c("PLR", "RF"))
  expect_equal(object$nfac, 1:2)
  expect_equal(object$cmode, 1)
  expect_equal(object$X, aperm(dat$x, c(3, 1, 2)))
  expect_length(object$priorweights, 3)
  expect_length(object$priorweights[[1]]$weight, 42)
  expect_null(object$ycenter)
  object <- splits(dat$x, dat$ynum, family = "gaussian", light = TRUE)
  expect_null(object$X)
  expect_null(object$priorweights)
  train <- object$trainIDs[[3]]
  expect_equal(object$ycenter[3], mean(dat$ynum[train]))
  expect_equal(object$yscale[3], sd(dat$ynum[train]))
})

test_that("cpfa() uses its default values", {
  dat <- makedata("pca")
  expect_output(
    object <- quiet(cpfa(dat$x, dat$y, model = "pca", method = "PLR", 
                         family = "binomial")), "nrep = 5")
  hand <- quiet(
            cpfa(dat$x, dat$y, z = NULL, model = "pca", nfac = 1, nrep = 5, 
                 ratio = 0.8, nfolds = 10, align = FALSE, method = "PLR", 
                 family = "binomial", parameters = list(), 
                 type.out = "descriptives", foldid = NULL, prior = NULL, 
                 cmode = NULL, seeds = 1:5, plot.out = FALSE, 
                 parallel = FALSE, verbose = FALSE, compscale = TRUE, 
                 pcarot = "unrotated", light = FALSE, stratify = FALSE))
  same <- setdiff(names(hand), "opt.model")
  expect_equal(unclass(object)[same], unclass(hand)[same])
  expect_length(object$testIDs, 5)
  expect_equal(lengths(object$testIDs), rep(12, 5))
})

test_that("cpfa() accepts repeated values in 'type.out'", {
  dat <- makedata("pca")
  object <- splits(dat$x, dat$y, "pca", type.out = c("measures", "Measures"))
  expect_equal(object$measure, splits(dat$x, dat$y, "pca")$measure)
  expect_null(object$descriptive)
  for (type.out in list(rep("descriptives", 3), 
                        c("measures", "descriptives"))) {
     object <- splits(dat$x, dat$y, "pca", type.out = type.out)
     expect_named(object$descriptive, c("mean", "median", "sd"))
     expect_null(object$measure)
  }
})

test_that("cpfa() draws box plots", {
  dat <- makedata("pca")
  noplot(expect_silent(splits(dat$x, dat$y, "pca", plot.out = TRUE)))
  noplot(expect_silent(splits(dat$x, dat$ynum, "pca", family = "gaussian", 
                              plot.out = TRUE, plot.measures = "rsq")))
  drawn <- list()
  local_mocked_bindings(boxplot = function(formula, data, ylim, ...) {
    drawn[[length(drawn) + 1]] <<- list(formula = formula, data = data, 
                                        ylim = ylim)
  }, .package = "cpfa")
  object <- splits(dat$x, dat$y, "pca", method = c("PLR", "SVM"), 
                   plot.out = TRUE, plot.measures = c("tpr", "ACC"))
  expect_equal(sapply(drawn, function(d) all.vars(d$formula)[1]), 
               c("acc", "tpr"))
  expect_equal(drawn[[1]]$ylim, c(0, 1))
  expect_equal(drawn[[1]]$data$acc, as.numeric(object$measure[, "acc", ]))
  expect_equal(drawn[[1]]$data$method, rep(c("plr", "svm"), 6))
  expect_equal(drawn[[1]]$data$nfac, rep(rep(1:2, each = 2), 3))
  drawn <- list()
  object <- splits(dat$x, dat$ynum, "pca", family = "gaussian", 
                   plot.out = TRUE)
  expect_equal(all.vars(drawn[[1]]$formula)[1], "rmse")
  expect_equal(drawn[[1]]$ylim, range(object$measure[, "rmse", ]))
})

test_that("a box plot without values is left out (bug 29)", {
  x <- makedata("pca")$x
  y <- factor(c(1, 1, 1, rep(0, 57)))
  object <- NULL
  noplot(expect_warning(
    object <- splits(x, y, "pca", method = "NN", nrep = 2, seeds = c(3, 5), 
                     ratio = 0.95, plot.out = TRUE, plot.measures = "tpr"), 
    "no box plot was created"))
  expect_true(all(is.nan(object$measure[, "tpr", ])))
})

test_that("cpfa() warns once about Parafac2 weights with arbitrary signs", {
  dat <- makedata("parafac2")
  count <- countwarnings(splits(dat$x, dat$y, "parafac2", nfac = 2, 
                                const = rep("uncons", 3)), "signwarning")
  expect_equal(count, 1)
})

test_that("cpfa() rejects invalid input", {
  dat <- makedata("pca")
  bad <- list(
    list("'model' not specified", model = c("pca", "tucker")),
    list("'nrep' must be an integer", nrep = 1.5),
    list("between 0 and 1", ratio = 1),
    list("between 0 and 1", ratio = 0),
    list("no observations remain", ratio = 0.999),
    list("length equal to input 'nrep'", seeds = 1:2),
    list("'seeds' must be of class", seeds = letters[1:3]),
    list("not valid", type.out = "raw"),
    list("not valid", type.out = c("measures", "raw")),
    list("'seeds' must contain only finite", seeds = c(1, NA, 3)),
    list("'seeds' must contain only finite", seeds = c(1, 2, 1e10)),
    list("'nfac' must be numeric", nfac = NULL),
    list("'nfac' must contain only finite", nfac = c(1, NA)),
    list("'nfac' must contain at least one", nfac = numeric(0)),
    list("'cmode' must contain only a single", cmode = 1:2),
    list("'cmode' must be a finite", cmode = NA_real_),
    list("'parallel' must be of class", parallel = 1),
    list("'light' must be of class", light = 1),
    list("'light' cannot be NA", light = NA),
    list("'z' cannot contain NaN or Inf", z = matrix(c(Inf, 1:59))),
    list("'z' cannot contain NaN or Inf", z = matrix(c(NaN, 1:59))),
    list("'z' cannot contain missing", z = matrix(c(NA, 1:59))),
    list("'z' must be of class 'matrix'", z = data.frame(1:60)),
    list("'z' must be numeric", z = matrix(as.character(1:60))),
    list("'z' must be numeric", z = matrix(1:60 + 1i)),
    list("rows equal to", z = matrix(rnorm(9))),
    list("non-zero variance", z = matrix(1, 60, 1)),
    list("non-zero variance", z = cbind(1:60, 1)),
    list("'stratify' must be of class", stratify = "yes"),
    list("'align' must be of class", align = 1),
    list("'plot.out' must be of class", plot.out = 1),
    list("Length of 'y'", y = factor(0:1)),
    list("'x' cannot contain missing", x = replace(dat$x, 5, NA)),
    list("'x' must be numeric", x = replace(dat$x, 5, "a")),
    list("cannot be of a different class", x = 1:60),
    list("only accepted values", plot.out = TRUE, plot.measures = "auc"),
    list("only accepted values", plot.out = TRUE, 
         plot.measures = c("acc", "auc")),
    list("only accepted values", plot.out = TRUE, plot.measures = NA),
    list("only accepted values", plot.out = TRUE, 
         plot.measures = character(0)),
    list("is not valid", method = "LDA"))
  unchecked <- function(...) stop("input was not checked")
  for (arg in bad) {
     call <- list(x = dat$x, y = dat$y, model = "pca")
     call[names(arg[-1])] <- arg[-1]
     with_mocked_bindings(
       expect_error(do.call(splits, call), arg[[1]], label = arg[[1]]), 
       tunecpfa = unchecked, .package = "cpfa")
  }
  with_mocked_bindings(
    expect_error(splits(makedata()$x, dat$y, cmode = 1:2), "a single value"), 
    tunecpfa = unchecked, .package = "cpfa")
  expect_warning(splits(dat$x, dat$y, "pca", seeds = c(1, 1, 2)), 
                 "Not all seeds are unique")
  expect_warning(splits(dat$x, dat$y, "pca", align = TRUE), 
                 "alignment was not implemented")
  count <- countwarnings(splits(dat$x, dat$ynum, "pca", family = "gaussian", 
                                prior = c(0.5, 0.5)), "'prior' is ignored")
  expect_equal(count, 1)
  dat <- makedata()
  expect_error(splits(dat$x, dat$y, align = TRUE, nrep = 1), 
               "greater than 1")
})

test_that("cpfa() reports replications in which a model ended abnormally", {
  dat <- makepositive()
  expect_warning(
    object <- splits(dat$x, dat$y, nfac = c(1, 5), nstart = 1, nrep = 5, 
                     const = rep("nonneg", 3), method = "RF"), 
    "replications \\(of 5\\)")
  expect_equal(dim(object$cflag), c(5, 2))
  expect_equal(colnames(object$cflag), c("fac.1", "fac.5"))
  expect_true(all(object$cflag[, "fac.1"] < 2))
  expect_true(any(object$cflag[, "fac.5"] == 2))
  expect_true(all(is.finite(object$measure[, "acc", ])))
  expect_true(all(replicated()$cflag < 2))
  expect_null(replicated("binomial", "pca")$cflag)
  dat <- makedata()
  count <- countwarnings(splits(dat$x, dat$y), "ended\\s+abnormally")
  expect_equal(count, 0)
  local_mocked_bindings(parafac = abnormal("parafac"), .package = "cpfa")
  count <- countwarnings(splits(dat$x, dat$y), "ended\\s+abnormally")
  expect_equal(count, 1)
  expect_warning(object <- splits(dat$x, dat$y), 
                 "\\(of 3\\):\\s+3 with 2 component\\(s\\)\\. The reason")
  expect_warning(splits(dat$x, dat$y, nrep = 1), 
                 "\\(of 1\\):\\s+1 with 2 component\\(s\\)\\. The reason")
  expect_equal(object$cflag[, "fac.2"], rep(2, 3))
})