workers <- 
  function() 
{
    skip_on_cran()
    once("cluster", parallel::makeCluster(2))
}

test_that("parallel results are the same for the same seed", {
  cl <- workers()
  dat <- makedata()
  run <- function() {
    tfit(dat$x, dat$y, nfac = 1:2, method = allmethods, parallel = TRUE, 
         cl = cl)
  }
  one <- run()
  two <- run()
  expect_equal(one$train.weights, two$train.weights)
  expect_equal(one$kcv.error, two$kcv.error)
  expect_equal(one$opt.param, two$opt.param)
})

test_that("parallel cross-validation agrees with sequential results", {
  cl <- workers()
  dat <- makedata("pca", nclass = 3)
  foldid <- rep(1:3, each = 20)
  for (family in c("multinomial", "gaussian")) {
     y <- dat$y
     methods <- c("PLR", "SVM", "RDA")
     if (family == "gaussian") {
       y <- dat$ynum
       methods <- methods[-3]
     }
     one <- tfit(dat$x, y, "pca", nfac = 1:2, method = methods, 
                 family = family, foldid = foldid)
     two <- tfit(dat$x, y, "pca", nfac = 1:2, method = methods, 
                 family = family, foldid = foldid, parallel = TRUE, cl = cl)
     expect_equal(two$kcv.error, one$kcv.error)
     expect_equal(two$opt.param, one$opt.param)
  }
})

test_that("parallel folds with one observation are used correctly (bug 2)", {
  cl <- workers()
  doParallel::registerDoParallel(cl)
  on.exit(foreach::registerDoSEQ())
  set.seed(3)
  label <- rep(0:2, length.out = 24)
  x <- cbind(rnorm(24) + 8 * label, rnorm(24))
  grids <- list(svm = expand.grid(c(0.05, 0.5), 1, c(0.4, 0.8)), 
                gbm = expand.grid(0.3, 1:2, 1, 10), 
                rda = expand.grid(c(0.1, 0.8), c(0, 0.5)), 
                rf = data.frame(50, 2), nn = data.frame(2, 0.01))
  for (family in c("binomial", "multinomial", "gaussian")) {
     y <- factor(label)
     if (family == "binomial") {y <- factor((label > 0) + 0)}
     if (family == "gaussian") {y <- x[, 1] + rnorm(24, sd = 0.5)}
     for (name in names(grids)) {
        if ((name == "rda") && (family == "gaussian")) {next}
        call <- list(x = x, y = y, foldid = 1:24, nfolds = 24)
        call[[paste0(name, ".grid")]] <- grids[[name]]
        if (name == "rda") {
          call$y <- as.numeric(y) - 1
        } else {
          call$family <- family
        }
        if (name == "nn") {
          call <- c(call, list(entropy = (family == "binomial"), 
                               softmax = (family == "multinomial"), 
                               linout = (family == "gaussian")))
        }
        errors <- sapply(c(FALSE, TRUE), function(parallel) {
                    set.seed(1)
                    call$parallel <- parallel
                    return(do.call(paste0("kcv.", name), call)$error)})
        if (name %in% c("svm", "gbm", "rda")) {
          expect_equal(errors[2], errors[1], label = paste(name, family))
        } else {
          limit <- 0.15
          if (family == "gaussian") {limit <- 0.25 * var(y)}
          expect_true(all(errors < limit), label = paste(name, family))
        }
     }
  }
})

test_that("parallel component models use new random numbers each time", {
  cl <- workers()
  dat <- makedata()
  object <- tfit(dat$x, dat$y, nfac = 1:2, parallel = TRUE, cl = cl, 
                 foldid = rep(1:3, 20))
  set.seed(10)
  for (w in 1:2) {
     parallel::clusterSetRNGStream(cl, 
                                   iseed = sample.int(.Machine$integer.max, 1))
     fit <- multiway::parafac(dat$x, nfac = w, nstart = 2, verbose = FALSE, 
                              const = constraint("parafac"), parallel = TRUE,
                              cl = cl)
     expect_equal(object$Bweights[[w]], fit$B, tolerance = 1e-10)
  }
})

test_that("cpfa(), pficpfa(), and enscpfa() can be used in parallel", {
  cl <- workers()
  dat <- makedata()
  run <- function() {
    splits(dat$x, dat$y, method = c("PLR", "RF", "GBM"), align = TRUE, 
           seeds = 1:3, parallel = TRUE, cl = cl)
  }
  object <- run()
  expect_equal(run()$measure, object$measure)
  importance <- function() {
    set.seed(1)
    pficpfa(object, nshuffles = 3, parallel = TRUE, cl = cl)
  }
  out <- importance()
  expect_equal(importance(), out)
  counts <- out$mean[out$metric == "acc"] * 3 * 3 * 18
  expect_equal(counts, round(counts))
  sequential <- pficpfa(object, nshuffles = 3)
  expect_equal(out[, c("nfac", "feature", "method", "metric", "n")], 
               sequential[, c("nfac", "feature", "method", "metric", "n")])
  ensemble <- function() {
    set.seed(1)
    enscpfa(object, method = c("PLR", "GBM"), weights = "stack", nfolds = 3, 
            parallel = TRUE, cl = cl)
  }
  out <- ensemble()
  expect_equal(ensemble(), out)
  expect_error(with_mocked_bindings(ensemble(), .package = "cpfa", 
                 probhelper = function(...) stop("main process")), 
               "main process")
  expect_equal(out, with_mocked_bindings(ensemble(), .package = "cpfa", 
                      fithelper = function(...) stop("main process")))
  models <- c("fac.1plr", "fac.1gbm", "fac.2plr", "fac.2gbm")
  expect_equal(rownames(out$measure)[1:4], models)
  expect_equal(out$measure[1:4, 1:11, ], object$measure[models, , ])
  set.seed(1)
  noplot(one <- plotcpfa(object, nstart = 4, parallel = TRUE, cl = cl))
  set.seed(1)
  noplot(two <- plotcpfa(object, nstart = 4, parallel = TRUE, cl = cl))
  expect_equal(one, two)
})

test_that("parallel permutation importance agrees with sequential results", {
  cl <- workers()
  importance <- function(object, parallel, type = "marginal", ...) {
    set.seed(1)
    pficpfa(object, parallel = parallel, cl = cl, type = type, ...)
  }
  object <- withoutclass(aligned("multinomial"), 1:3)
  fpr <- sapply(c(TRUE, FALSE), function(parallel) {
           out <- importance(object, parallel, nshuffles = 10)
           return(out$mean[out$metric == "fpr"])})
  expect_true(all(abs(fpr[, 1] - fpr[, 2]) < 0.1))
  dat <- makedata()
  z <- matrix(dat$scores[, 1] + rnorm(60, sd = 0.3))
  for (family in c("binomial", "gaussian")) {
     y <- dat$y
     if (family == "gaussian") {y <- dat$ynum}
     object <- splits(dat$x, y, nfac = 1, family = family, z = z, 
                      align = TRUE)
     if (family == "gaussian") {metric <- "mae"} else {metric <- "acc"}
     means <- list()
     for (type in c("marginal", "conditional")) {
        values <- sapply(c(TRUE, FALSE), function(parallel) {
                    out <- importance(object, parallel, type, nshuffles = 25)
                    return(abs(out$mean[out$metric == metric]))})
        limit <- 0.25 * max(mean(values[, 2]), 0.1)
        expect_lt(mean(abs(values[, 1] - values[, 2])), limit, label = type)
        means[[type]] <- values[, 1]
     }
     expect_gt(sum(means$marginal), 1.5 * sum(means$conditional))
  }
})

test_that("a cluster that was not supplied is created and closed", {
  skip_on_cran()
  sizes <- NULL
  local_mocked_bindings(detectCores = function(...) 3, 
                        makeCluster = function(spec, ...) {
                          sizes <<- c(sizes, spec)
                          return(parallel::makeCluster(spec, ...))
                        }, .package = "cpfa")
  before <- nrow(showConnections())
  closed <- function(name) {
    expect_equal(nrow(showConnections()), before, label = name)
    expect_equal(foreach::getDoParWorkers(), 1, label = name)
  }
  dat <- makedata("pca")
  run <- function(...) {
    tfit(dat$x, dat$y, "pca", method = c("PLR", "SVM"), parallel = TRUE, ...)
  }
  one <- run()
  closed("tunecpfa")
  expect_equal(one$kcv.error, run(parallel = FALSE)$kcv.error)
  object <- splits(dat$x, dat$y, "pca", method = c("PLR", "SVM"), 
                   parallel = TRUE)
  closed("cpfa")
  out <- enscpfa(object, weights = "stack", nfolds = 3, parallel = TRUE)
  closed("enscpfa")
  expect_equal(out$measure[1:4, 1:11, ], object$measure)
  dat <- makedata()
  object <- splits(dat$x, dat$y, align = TRUE)
  noplot(plotcpfa(object, nstart = 2, parallel = TRUE))
  closed("plotcpfa")
  out <- pficpfa(object, nshuffles = 2, parallel = TRUE)
  closed("pficpfa")
  expect_equal(nrow(out), 3 * 11)
  expect_equal(sizes, rep(2, 5))
})

test_that("a cluster is closed after an error (bug 22)", {
  skip_on_cran()
  sizes <- NULL
  local_mocked_bindings(detectCores = function(...) 1, 
                        makeCluster = function(spec, ...) {
                          sizes <<- c(sizes, spec)
                          return(parallel::makeCluster(spec, ...))
                        }, .package = "cpfa")
  before <- nrow(showConnections())
  dat <- makedata()
  object <- splits(dat$x, dat$y, align = TRUE)
  object$opt.model <- NULL
  calls <- list(
    function() tfit(dat$x, dat$y, const = "none", parallel = TRUE),
    function() splits(dat$x, dat$y, const = "none", parallel = TRUE),
    function() noplot(plotcpfa(object, const = "none", parallel = TRUE)),
    function() pficpfa(object, nshuffles = 2, parallel = TRUE),
    function() enscpfa(object, weights = "stack", parallel = TRUE))
  for (i in seq_along(calls)) {
     expect_error(calls[[i]]())
     expect_equal(nrow(showConnections()), before, label = i)
     expect_equal(foreach::getDoParWorkers(), 1, label = i)
     expect_equal(sizes, rep(1, i))
  }
})

test_that("one worker is used if the number of cores is unknown (bug 83)", {
  sizes <- NULL
  local_mocked_bindings(detectCores = function(...) NA_integer_, 
                        makeCluster = function(spec, ...) {
                          sizes <<- c(sizes, spec)
                          stop("cluster is not needed")
                        }, .package = "cpfa")
  dat <- makedata()
  object <- splits(dat$x, dat$y, align = TRUE)
  calls <- list(
    function() tfit(dat$x, dat$y, parallel = TRUE),
    function() splits(dat$x, dat$y, parallel = TRUE),
    function() noplot(plotcpfa(object, parallel = TRUE)),
    function() pficpfa(object, nshuffles = 2, parallel = TRUE),
    function() enscpfa(object, weights = "stack", parallel = TRUE))
  for (i in seq_along(calls)) {
     expect_error(calls[[i]](), "cluster is not needed")
     expect_equal(sizes, rep(1, i))
  }
})

test_that("method GBM uses a single thread", {
  threads <- NULL
  keep <- function(n) threads <<- c(threads, if (is.null(n)) NA else n)
  train <- xgboost::xgb.train
  convert <- xgboost::xgb.DMatrix
  local_mocked_bindings(xgb.train = function(params, ...) {
    keep(params$nthread)
    return(train(params = params, ...))}, .package = "xgboost")
  local_mocked_bindings(xgb.DMatrix = function(..., nthread = NULL) {
    keep(nthread)
    return(convert(..., nthread = nthread))}, .package = "cpfa")
  for (family in c("binomial", "multinomial", "gaussian")) {
     dat <- makedata(nclass = 2 + (family == "multinomial"))
     y <- if (family == "gaussian") dat$ynum else dat$y
     run <- list(
       function() object <<- splits(dat$x, y, nfac = 1, family = family, 
                                    method = c("PLR", "GBM"), align = TRUE),
       function() pficpfa(object, nshuffles = 1), 
       function() enscpfa(object, weights = "stack", nfolds = 3))
     object <- NULL
     for (f in run) {
        threads <- NULL
        quiet(f())
        expect_gt(length(threads), 0)
        expect_equal(threads, rep(1, length(threads)))
     }
  }
})

test_that("a cluster that was supplied stays open", {
  cl <- workers()
  expect_equal(unlist(parallel::clusterEvalQ(cl, 1 + 1)), c(2, 2))
  parallel::stopCluster(cl)
  foreach::registerDoSEQ()
  expect_error(parallel::clusterEvalQ(cl, 1 + 1))
})