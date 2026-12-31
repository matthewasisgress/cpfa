equalrows <- 
  function(modes) 
{
    dat <- makedata("parafac2", modes)
    if (modes == 3) {
      dat$x <- lapply(dat$x, function(m) m[1:6, ])
    } else {
      dat$x <- lapply(dat$x, function(m) m[1:6, , ])
    }
    dat$array <- array(unlist(dat$x), c(dim(dat$x[[1]]), 60))
    return(dat)
}

test_that("Parafac2 gives the same results for a list and an array", {
  skip_on_cran()
  for (modes in 3:4) {
     dat <- equalrows(modes)
     foldid <- rep(1:3, 15)
     one <- tfit(dat$x[1:45], dat$y[1:45], "parafac2", modes = modes, 
                 foldid = foldid)
     two <- tfit(subobs(dat$array, 1:45), dat$y[1:45], "parafac2", 
                 modes = modes, foldid = foldid)
     expect_equal(two$train.weights, one$train.weights)
     expect_equal(two$kcv.error, one$kcv.error)
     set.seed(1)
     hand <- predict(one, dat$x[46:60], type = "prob")
     set.seed(1)
     new <- subobs(dat$array, 46:60)
     expect_equal(predict(two, new, type = "prob"), hand)
     one <- splits(dat$x, dat$y, "parafac2", modes = modes, nrep = 2)
     x <- dat$array
     variables <- paste0("v", seq_len(ncol(x)))
     dimnames(x) <- c(list(NULL, variables), rep(list(NULL), modes - 2))
     two <- splits(x, dat$y, "parafac2", modes = modes, nrep = 2)
     expect_equal(two$measure, one$measure)
     expect_equal(two$X, one$X, ignore_attr = TRUE)
     expect_equal(dimnames(two$X[[60]])[[2]], variables)
     three <- tfit(x, dat$y, "parafac2", modes = modes)
     expect_equal(dimnames(three$x[[60]])[[2]], variables)
  }
  expect_warning(tfit(dat$array, dat$y, "parafac2", modes = 4, cmode = 1), 
                 "'cmode' is ignored")
  expect_warning(tfit(dat$x, dat$y, "parafac2", modes = 4, cmode = 1), 
                 "'cmode' is ignored")
  expect_warning(splits(dat$array, dat$y, "parafac2", modes = 4, cmode = 1, 
                        nrep = 2, method = "SVM"), "'cmode' is ignored")
  expect_warning(splits(dat$x, dat$y, "parafac2", modes = 4, cmode = 1, 
                        nrep = 2, method = "SVM"), "'cmode' is ignored")
})

test_that("PCA gives the same results for an array and a flat matrix", {
  dat <- makedata()
  flat <- t(matrix(dat$x, 30))
  ids <- 1:45
  one <- tfit(flat[ids, ], dat$y[ids], "pca")
  hand <- predict(one, flat[-ids, ], type = "classify.weights")
  two <- tfit(dat$x[, , ids], dat$y[ids], "pca", cmode = 3)
  expect_equal(two$train.weights, one$train.weights)
  expect_equal(predict(two, dat$x[, , -ids], type = "classify.weights"), hand)
  expect_equal(predict(two, type = "classify.weights"), 
               predict(one, type = "classify.weights"))
  x <- aperm(dat$x, c(1, 3, 2))
  two <- tfit(x[, ids, ], dat$y[ids], "pca", cmode = 2)
  expect_equal(two$train.weights, one$train.weights)
  expect_equal(predict(two, x[, -ids, ], type = "classify.weights"), hand)
  two <- tfit(flat[ids, ], dat$y[ids], "pca", cmode = 1)
  expect_equal(two$train.weights, one$train.weights)
  one <- splits(flat, dat$y, "pca")
  expect_equal(one$cmode, 1)
  expect_equal(splits(flat, dat$y, "pca", cmode = 1)$measure, one$measure)
  two <- splits(t(flat), dat$y, "pca", cmode = 2)
  expect_equal(two$measure, one$measure)
  expect_equal(two$X, t(flat))
  two <- splits(x, dat$y, "pca", cmode = 2)
  expect_equal(two$measure, one$measure)
  noplot(out <- plotcpfa(two))
  expect_equal(nrow(out$Aweights), 30)
  two <- splits(dat$x, dat$y, "pca")
  expect_equal(two$measure, one$measure)
  expect_true(two$flattened)
  expect_false(one$flattened)
  noplot(expect_no_warning(out <- plotcpfa(two)))
  expect_equal(nrow(out$Aweights), 30)
  for (cmode in 1:3) {
     noplot(expect_warning(out <- plotcpfa(two, cmode = cmode), 
                           "'cmode' is ignored"))
     expect_equal(nrow(out$Aweights), 30)
  }
})

test_that("arrays can have a mode with one level (bug 40)", {
  skip_on_cran()
  dat <- makedata("pca")
  x <- t(dat$x)
  for (dims in list(c(11, 1, 60), c(1, 11, 60), c(11, 1, 1, 60))) {
     modes <- length(dims)
     full <- array(x, dims)
     slabs <- lapply(1:60, function(k) array(x[, k], dims[-modes]))
     for (model in c("parafac", "parafac2")) {
        weights <- svd(x)$v[, 1]
        if (model == "parafac2") {
          weights <- abs(weights)
          if (dims[1] > 1) {weights <- sqrt(colSums(x^2))}
        }
        object <- tfit(full, dat$y, model, nfac = 1, modes = modes, 
                       ctol = 1e-8)
        expect_equal(abs(cor(object$train.weights[[1]][, 1], weights)), 1, 
                     tolerance = 1e-3)
        out <- predict(object, full, type = "classify.weights")[[1]]
        expect_equal(abs(cor(out[, 1], weights)), 1, tolerance = 1e-3)
        if (model == "parafac2") {
          expect_equal(predict(object, slabs, type = "classify.weights")[[1]], 
                       out)
          two <- tfit(slabs, dat$y, model, nfac = 1, modes = modes, 
                      ctol = 1e-8)
          expect_equal(two$train.weights, object$train.weights)
        }
        nfac <- 2
        if ((model == "parafac2") && (dims[1] == 1)) {nfac <- 1}
        one <- splits(full, dat$y, model, nfac = nfac, modes = modes)
        two <- splits(full, dat$y, model, nfac = nfac, modes = modes, 
                      align = TRUE)
        expect_equal(two$measure, one$measure)
        for (k in seq_len(NROW(two$changeorders[[1]]))) {
           moved <- two$changeorders[[1]][k, ]
           pick <- function(object, part) {
             object$train.weights[[part]][[moved[1]]][[1]]
           }
           for (part in c("Btrain.weights", "Classtrain.weights")) {
              expect_equal(pick(two, part), 
                           pick(one, part)[, moved[-1], drop = FALSE], 
                           ignore_attr = TRUE)
           }
        }
     }
  }
})

test_that("plotcpfa() accepts a new classification mode", {
  dat <- makedata()
  object <- splits(aperm(dat$x, c(3, 1, 2)), dat$y, cmode = 1, nfac = 2)
  plotted <- function(...) {
    set.seed(1)
    noplot(out <- plotcpfa(object, nstart = 1, verbose = FALSE, ...))
    return(sapply(out[1:3], nrow))
  }
  expect_equal(plotted(), c(6, 5, 60), ignore_attr = TRUE)
  expect_equal(plotted(cmode = 1), c(6, 5, 60), ignore_attr = TRUE)
  expect_equal(plotted(cmode = 2), c(60, 5, 6), ignore_attr = TRUE)
  dat <- makedata("pca")
  object <- splits(dat$x, dat$y, "pca", nfac = 2)
  noplot(out <- plotcpfa(object, cmode = 1))
  expect_equal(nrow(out$Aweights), 11)
  noplot(out <- plotcpfa(object, cmode = 2))
  expect_equal(nrow(out$Aweights), 60)
  expect_error(plotcpfa(object, cmode = 3), "must be 1 or 2")
})

test_that("additional features work for each model", {
  z <- matrix(rnorm(120, 3), 60)
  for (model in c("parafac", "parafac2")) {
     for (modes in 3:4) {
        dat <- makedata(model, modes)
        object <- tfit(subobs(dat$x, 1:45), dat$y[1:45], model, 
                       modes = modes, z = z[1:45, ])
        new <- subobs(dat$x, 46:60)
        out <- predict(object, new, newdata.z = z[46:60, ], 
                       type = "classify.weights")[[1]]
        hand <- scale(z[46:60, ], colMeans(z[1:45, ]), 
                      apply(z[1:45, ], 2, sd))
        expect_equal(dim(out), c(15, 4))
        expect_equal(out[, 3:4], hand, ignore_attr = TRUE)
        expect_error(predict(object, new, newdata.z = z[1:9, ], 
                             type = "prob"), "number of levels")
     }
  }
})

test_that("weights are not rescaled when 'compscale' is FALSE", {
  for (s in list(c("parafac", 3), c("parafac", 4), c("parafac2", 3), 
                 c("parafac2", 4), c("pca", 2))) {
     modes <- as.numeric(s[2])
     dat <- makedata(s[1], modes)
     one <- tfit(dat$x, dat$y, s[1], modes = modes)
     two <- tfit(dat$x, dat$y, s[1], modes = modes, compscale = FALSE)
     expect_equal(scale(two$train.weights[[1]]), one$train.weights[[1]], 
                  ignore_attr = TRUE)
     expect_false(two$sscales[[1]])
     set.seed(1)
     out <- predict(two, subobs(dat$x, 1:5), type = "classify.weights")[[1]]
     expect_equal(out, two$train.weights[[1]][1:5, ], ignore_attr = TRUE, 
                  tolerance = 0.01)
  }
})

test_that("invalid 'x' and 'newdata' are rejected", {
  lists <- makedata("parafac2")$x
  arrays <- makedata("parafac2", 4)$x
  change <- function(x, new, k = 2) {x[[k]] <- new; return(x)}
  three <- makedata()$x
  flat <- makedata("pca")$x
  y <- makedata()$y
  none <- "at least one (level|observation)"
  bad <- list(
    list("parafac", array(1, c(2, 2, 2, 2, 60)), "3-way or 4-way array"),
    list("parafac", lists, "class 'list'"),
    list("parafac", flat, "class 'matrix'"),
    list("parafac", 1:60, "class 'array' for any model"),
    list("parafac", replace(three, 1, Inf), "contain (NaN or )?Inf"),
    list("parafac", replace(three, 1, NaN), "contain NaN"),
    list("parafac", replace(three, 1, NA), "contain missing"),
    list("parafac", three + 1i, "must be numeric"),
    list("parafac", three[0, , ], none),
    list("parafac", three[, 0, ], none),
    list("parafac2", array(1, c(2, 2, 2, 2, 60)), "3-way or 4-way array"),
    list("parafac2", replace(three, 1, Inf), "contain (NaN or )?Inf"),
    list("parafac2", replace(three, 1, NaN), "contain NaN"),
    list("parafac2", replace(three, 1, NA), "contain missing"),
    list("parafac2", three + 1i, "must be numeric"),
    list("parafac2", three[0, , ], none),
    list("parafac2", as.list(1:60), "only numeric.*matrices or only"),
    list("parafac2", list(), "only numeric.*matrices or only"),
    list("parafac2", change(lists, arrays[[2]]), "matrices or only"),
    list("parafac2", change(arrays, lists[[2]]), "matrices or only"),
    list("parafac2", change(lists, array("a", dim(lists[[2]]))), 
         "matrices or only"),
    list("parafac2", change(lists, as.data.frame(lists[[2]])), 
         "matrices or only"),
    list("parafac2", change(lists, replace(lists[[2]], 1, NaN)), "contain NaN"),
    list("parafac2", change(lists, replace(lists[[2]], 1, Inf)),
         "contain (NaN or )?Inf"),
    list("parafac2", change(lists, replace(lists[[2]], 1, NA)),
         "contain missing"),
    list("parafac2", change(lists, lists[[2]] + 1i), "matrices or only"),
    list("parafac2", change(lists, lists[[2]][0, ]), none),
    list("parafac2", lapply(lists, function(m) m[, 0]), none),
    list("parafac2", change(arrays, arrays[[2]][0, , ]), none),
    list("parafac2", change(lists, lists[[2]][, 1:3]), "same"),
    list("parafac2", change(arrays, arrays[[2]][, 1:3, ]), "number of col"),
    list("parafac2", change(arrays, arrays[[2]][, , 1:2]), "number of slabs"),
    list("parafac2", change(lists, lists[[60]][, 1:3], 60), "same"),
    list("parafac2", change(arrays, arrays[[60]][, 1:3, ], 60), "columns"),
    list("parafac2", change(arrays, arrays[[60]][, , 1:2], 60), "slabs"),
    list("parafac2", flat, "class 'matrix'"),
    list("pca", replace(flat, 1, Inf), "contain (NaN or )?Inf"),
    list("pca", replace(flat, 1, NaN), "contain NaN"),
    list("pca", replace(flat, 1, NA), "contain missing"),
    list("pca", flat + 1i, "must be numeric"),
    list("pca", array(as.raw(1), dim(flat)), "must be numeric"),
    list("pca", flat[, 0], "at least one level|Number of variables"))
  objects <- list(parafac = tuned()$object, pca = tuned("binomial", 
                                                        "pca")$object, 
                  parafac2 = tuned("binomial", "parafac2")$object)
  fourway <- list(parafac = tuned("binomial", "parafac", 4)$object, 
                  parafac2 = tuned("binomial", "parafac2", 4)$object)
  unchecked <- function(...) stop("input was not checked")
  local_mocked_bindings(parafac = unchecked, parafac2 = unchecked, 
                        .package = "cpfa")
  for (arg in bad) {
     label <- paste(arg[[1]], arg[[3]])
     expect_error(tfit(arg[[2]], y, arg[[1]]), arg[[3]], label = label)
     with_mocked_bindings(
       expect_error(splits(arg[[2]], y, arg[[1]]), arg[[3]], label = label), 
       tunecpfa = unchecked, .package = "cpfa")
     expect_error(predict(objects[[arg[[1]]]], arg[[2]], type = "prob"), 
                  arg[[3]], label = label)
  }
  expect_error(tfit(lists, y[-1], "parafac2"), "Length of 'y'")
  expect_error(splits(lists, y[-1], "parafac2"), "Length of 'y'")
  expect_error(tfit(three, y[-1], "pca"), "unless input 'cmode'")
  expect_error(splits(three, y[-1], "pca"), "unless input 'cmode'")
  expect_error(splits(three, y, cmode = 4), "must be 1, 2, or 3")
  expect_error(splits(flat, y, "pca", cmode = 3), "must be 1 or 2")
  predicted <- function(name, new, ...) {
    predict(objects[[name]], new, type = "prob", ...)
  }
  expect_error(predicted("parafac2", lapply(lists, function(m) m[, 1:3])), 
               "B mode")
  new <- makedata("parafac", 4)$x[, , 1:2, ]
  expect_error(predict(fourway$parafac, new, type = "prob"), "C mode")
  new <- lapply(arrays, function(m) m[, , 1:2])
  expect_error(predict(fourway$parafac2, new, type = "prob"), "C mode")
})

test_that("a list can contain logical matrices", {
  dat <- makedata("parafac2")
  logical <- lapply(dat$x, function(m) m > 0)
  number <- lapply(logical, function(m) m + 0)
  results <- lapply(list(logical, number), function(x) {
               object <- tfit(x, dat$y, "parafac2")
               set.seed(1)
               list(object$kcv.error, predict(object, x[1:5], type = "prob"))})
  expect_equal(results[[1]], results[[2]])
})

test_that("cpfa() and tunecpfa() have the defaults in the help files", {
  values <- list(nfac = 1, nfolds = 10, verbose = TRUE, compscale = TRUE)
  expect_equal(as.list(formals(tunecpfa)[names(values)]), values)
  values <- c(values, list(nrep = 5, ratio = 0.8, align = FALSE, 
                           plot.out = FALSE, light = FALSE, stratify = FALSE))
  expect_equal(as.list(formals(cpfa)[names(values)]), values)
  for (name in c("cpfa", "tunecpfa", "plotcpfa", "pficpfa", "enscpfa",
                 paste0("kcv.", tolower(allmethods)))) {
     expect_false(formals(name)$parallel, label = name)
  }
})

test_that("two folds can be used for tuning (bug 8)", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     dat <- makedata("pca", nclass = 2 + (family == "multinomial"))
     y <- dat$y
     if (family == "gaussian") {y <- dat$ynum}
     object <- tfit(dat$x[1:45, ], y[1:45], "pca", nfac = 1:2, nfolds = 2, 
                    method = c("PLR", "SVM"), family = family)
     plr <- object$opt.model[[2]][[1]]
     expect_s3_class(plr, "glmnet")
     features <- predict(object, dat$x[46:60, ], type = "classify.weights")
     hand <- predict(plr, as.matrix(features[[2]]), type = "response", 
                     s = object$opt.param$lambda[2])
     if (family == "gaussian") {
       out <- predict(object, dat$x[46:60, ], type = "response")
       expect_equal(out$fac.2plr, hand[, 1] * sd(y[1:45]) + mean(y[1:45]), 
                    ignore_attr = TRUE)
     } else {
       out <- predict(object, dat$x[46:60, ], type = "prob")
       expect_equal(out$fac.2plr, drop(hand), ignore_attr = TRUE)
     }
     out <- splits(dat$x, y, "pca", nfac = 1:2, nfolds = 2, family = family)
     expect_equal(enscpfa(out)$measure[1:2, 1:ncol(out$measure), ], 
                  out$measure)
  }
  dat <- makedata()
  object <- splits(dat$x, dat$y, nfolds = 2, align = TRUE)
  set.seed(1)
  out <- pficpfa(object, nshuffles = 2)
  expect_true(any(out$mean[out$metric == "acc"] > 0.1))
})

test_that("tunecpfa() uses 'prior' for three classes", {
  dat <- makedata("pca", nclass = 3)
  y <- factor(rep(c(0, 0, 0, 1, 1, 2), 10))
  weight <- tfit(dat$x, y, "pca", family = "multi")$priorweights$weight
  expect_equal(tapply(weight, y, unique) / weight[1], c(1, 1.5, 3), 
               ignore_attr = TRUE)
  prior <- c(0.5, 0.25, 0.25)
  weight <- tfit(dat$x, y, "pca", family = "multi", 
                 prior = prior)$priorweights$weight
  expect_equal(tapply(weight, y, unique) / weight[1], c(1, 2, 2), 
               ignore_attr = TRUE)
  expect_error(tfit(dat$x, y, "pca", family = "multi", prior = c(0.5, 0.5)), 
               "three or more")
  expect_error(tfit(dat$x, y, "pca", family = "multi", prior = rep(0.25, 4)), 
               "number of classes")
  expect_warning(tfit(dat$x, dat$ynum, "pca", family = "gaussian", 
                      prior = prior), "'prior' is ignored")
})

test_that("varimax rotation is used for each number of components", {
  dat <- makedata("pca")
  object <- tfit(dat$x, dat$y, "pca", nfac = 1:3, pcarot = "varimax")
  plain <- tfit(dat$x, dat$y, "pca", nfac = 1:3)
  expect_equal(object$const, "varimax")
  expect_equal(object$Aweights[[1]], plain$Aweights[[1]])
  expect_equal(plain$Aweights[[1]], svd(scale(dat$x, TRUE, FALSE), nv = 1)$v)
  for (w in 2:3) {
     hand <- unclass(varimax(plain$Aweights[[w]])$loadings)
     expect_equal(object$Aweights[[w]], hand, ignore_attr = TRUE)
  }
})

test_that("progress is printed for each method and model", {
  for (model in c("parafac", "parafac2", "pca")) {
     dat <- makedata(model)
     out <- capture.output(object <- tfit(dat$x, dat$y, model, nfac = 1:2, 
                                          method = allmethods, verbose = TRUE))
     out <- trimws(out)
     hand <- c(paste("model =", model), paste("method =", tolower(allmethods)))
     expect_equal(out[startsWith(out, "nfac")], 
                  c(paste("nfac = 1", hand), paste("nfac = 2", hand)))
  }
  out <- capture.output(object <- splits(dat$x, dat$y, "pca", verbose = TRUE))
  expect_equal(trimws(out[startsWith(out, "nrep")]), paste("nrep =", 1:3))
})