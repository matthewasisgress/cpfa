test_that("plotcpfa() fits the best number of components to all data", {
  skip_on_cran()
  for (model in c("parafac", "parafac2")) {
     for (modes in 3:4) {
        object <- replicated("binomial", model, modes)
        acc <- apply(object$measure[, "acc", ], 1, mean)
        best <- as.numeric(substr(names(which.max(acc)), 5, 5))
        set.seed(8)
        noplot(out <- plotcpfa(object, cmeasure = "acc", nstart = 2, 
                               verbose = FALSE))
        x <- makedata(model, modes)$x
        set.seed(8)
        fit <- multiwayfit[[model]](x, nfac = best, nstart = 2, 
                                    verbose = FALSE, 
                                    const = constraint(model, modes))
        expect_named(out, c("Aweights", "Bweights", "Cweights", "Dweights"))
        expect_equal(out$Aweights, fit$A)
        expect_equal(out$Bweights, fit$B)
        expect_equal(out$Cweights, fit$C)
        expect_equal(out$Dweights, fit$D)
     }
  }
})

test_that("plotcpfa() returns loadings and scores for model 'pca'", {
  dat <- makedata("pca")
  scores <- function(object, ...) {
    noplot(out <- plotcpfa(object, ...))
    best <- ncol(out$Aweights)
    expect_equal(out$Bweights, scale(dat$x, scale = FALSE) %*% out$Aweights, 
                 ignore_attr = TRUE)
    hand <- svd(scale(dat$x, scale = FALSE))$v[, 1:best, drop = FALSE]
    if (object$const == "varimax") {hand <- varimax(hand)$loadings}
    expect_equal(abs(out$Aweights), abs(unclass(hand)), ignore_attr = TRUE)
    return(best)
  }
  expect_true(scores(replicated("binomial", "pca")) %in% 1:2)
  object <- splits(t(dat$x), dat$y, "pca", cmode = 2, pcarot = "varimax", 
                   nfac = 2)
  expect_equal(scores(object), 2)
  expect_equal(object$const, "varimax")
})

test_that("plotcpfa() draws the weights that it returns", {
  plots <- values <- names <- list()
  local_mocked_bindings(
    image = function(x, y, z, main, zlim, col, ...) {
      plots[[main]] <<- list(z = z, limit = zlim, colors = unique(col))
      values[[main]] <<- z * NA
      names[[main]] <<- list()
      graphics::image(x = x, y = y, z = z, main = main, zlim = zlim, 
                      col = col, ...)
    }, 
    axis = function(side, at, labels, ...) {
      names[[length(names)]][[side]] <<- labels[order(at)]
    },
    text = function(x, y, labels, ...) {
      values[[length(values)]][x, y] <<- labels
    }, .package = "cpfa")
  modes <- c("A Weights", "B Weights", "C Weights")
  shown <- list(list("parafac", 3, 1:2), list("parafac", 4, 1:3), 
                list("parafac2", 3, 2), list("parafac2", 4, 2:3), 
                list("pca", 3, 1))
  for (s in shown) {
     object <- replicated("binomial", s[[1]], s[[2]])
     for (best in c("fac.1svm", "fac.2svm")) {
        object$measure[, "acc", ] <- 0
        object$measure[best, "acc", ] <- 1
        plots <- values <- names <- list()
        noplot(out <- plotcpfa(object, nstart = 1, verbose = FALSE))
        expect_named(plots, modes[s[[3]]])
        for (i in seq_along(plots)) {
           mat <- out[[s[[3]][i]]]
           hand <- t(mat[nrow(mat):1, , drop = FALSE])
           expect_equal(plots[[i]]$z, hand, ignore_attr = TRUE)
           expect_equal(plots[[i]]$limit, c(-1, 1) * max(abs(mat)))
           expect_equal(values[[i]], round(hand, 2), ignore_attr = TRUE)
           expect_equal(names[[i]], list(paste0("C", 1:ncol(mat)), 
                                         paste0("L", nrow(mat):1)))
           expect_gt(length(plots[[i]]$colors), 10)
        }
     }
     noplot(plotcpfa(object, nstart = 1, verbose = FALSE, supNum = TRUE))
     expect_true(all(is.na(unlist(values))))
  }
})

test_that("plotcpfa() uses the best mean or median of a measure", {
  object <- replicated()
  object$measure[] <- 0.5
  object$measure["fac.2svm", "acc", ] <- c(0.9, 0.9, 0)
  object$measure["fac.1rf", "acc", ] <- 0.7
  object$measure["fac.1rf", "err", ] <- 0.3
  object$measure["fac.2nn", "fs", ] <- NaN
  best <- function(...) {
    noplot(out <- plotcpfa(object, nstart = 1, verbose = FALSE, ...))
    return(ncol(out$Aweights))
  }
  expect_equal(best(), 1)
  expect_equal(best(meanvalue = FALSE), 2)
  expect_equal(best(cmeasure = "ERR"), 1)
  object$measure["fac.2svm", "tpr", ] <- c(NaN, 0.9, 0.9)
  expect_equal(best(cmeasure = "tpr"), 2)
  expect_equal(best(cmeasure = "tpr", meanvalue = FALSE), 2)
  object$measure["fac.1plr", c("ppv", "fdr"), ] <- NaN
  object$measure["fac.2nn", "ppv", ] <- 0.8
  object$measure["fac.2nn", "fdr", ] <- 0.2
  expect_equal(best(cmeasure = "ppv"), 2)
  expect_equal(best(cmeasure = "fdr"), 2)
  object$measure[, "fs", ] <- NaN
  expect_error(best(cmeasure = "fs"), "all values are 'NA'")
  object <- replicated("gaussian")
  object$measure[] <- 1
  object$measure["fac.2plr", "rmse", ] <- 0.5
  object$measure["fac.2plr", "rsq", ] <- 0.5
  expect_equal(best(), 2)
  expect_equal(best(cmeasure = "rsq"), 1)
})

test_that("plotcpfa() works when only descriptive statistics are stored", {
  dat <- makedata("pca")
  object <- splits(dat$x, dat$y, "pca", type.out = "descriptives", nfac = 2)
  noplot(out <- plotcpfa(object, supNum = TRUE))
  expect_equal(dim(out$Aweights), c(11, 2))
})

test_that("plotcpfa() can rescale weights and change signs", {
  for (model in c("parafac", "parafac2")) {
     object <- replicated("binomial", model)
     set.seed(8)
     noplot(out <- plotcpfa(object, nstart = 1, verbose = FALSE, 
                            scale.remode = "B", newscales = 3, 
                            scale.abmode = "C", sign.remode = "B", 
                            newsigns = -1, sign.abmode = "C"))
     expect_equal(sqrt(colMeans(out$Bweights^2)), rep(3, ncol(out$Bweights)))
     expect_true(all(colMeans(out$Bweights^3) < 0))
     noplot(out <- plotcpfa(object, nstart = 1, verbose = FALSE, 
                            scale.remode = "B", scale.abmode = "C", 
                            sign.remode = "B", sign.abmode = "C"))
     expect_equal(sqrt(colMeans(out$Bweights^2)), rep(1, ncol(out$Bweights)))
     expect_true(all(colMeans(out$Bweights^3) > 0))
     expect_error(plotcpfa(object, scale.remode = "B"), "'scale.abmode' must")
     expect_error(plotcpfa(object, scale.abmode = "C"), "'scale.abmode' must")
     expect_error(plotcpfa(object, sign.remode = "B"), "'sign.abmode' must")
     expect_error(plotcpfa(object, sign.abmode = "C"), "'sign.abmode' must")
  }
  object <- replicated("binomial", "pca")
  noplot(out <- plotcpfa(object, scale.remode = "A", sign.abmode = "C"))
  noplot(hand <- plotcpfa(object))
  expect_equal(out, hand)
})

test_that("plotcpfa() draws each plot in a separate figure", {
  before <- getHook("before.plot.new")
  on.exit(setHook("before.plot.new", before, "replace"), add = TRUE)
  figures <- NULL
  setHook("before.plot.new", function() {
    figures <<- rbind(figures, par("mfrow"))
  })
  noplot({
    par(mfrow = c(2, 3))
    plotcpfa(replicated(), nstart = 1, verbose = FALSE)
    expect_equal(par("mfrow"), c(2, 3))
  })
  expect_gt(nrow(figures), 1)
  expect_true(all(figures == 1))
})

test_that("plotcpfa() warns when it ignores 'cmode'", {
  draw <- function(model, ...) {
    set.seed(8)
    noplot(out <- plotcpfa(replicated("binomial", model), nstart = 1, 
                           verbose = FALSE, ...))
    return(out)
  }
  for (model in c("parafac", "parafac2")) {
     expect_no_warning(usual <- draw(model))
     if (model == "parafac") {
       expect_no_warning(out <- draw(model, cmode = 3))
     } else {
       expect_warning(out <- draw(model, cmode = 3), "'cmode' is ignored")
     }
     expect_equal(out, usual)
  }
})

test_that("plotcpfa() works when there is one model only", {
  object <- replicated()
  object$measure <- object$measure["fac.2svm", , , drop = FALSE]
  for (cmeasure in c("acc", "err")) {
     noplot(out <- plotcpfa(object, cmeasure = cmeasure, nstart = 1, 
                            verbose = FALSE))
     expect_equal(ncol(out$Aweights), 2)
  }
})

test_that("plotcpfa() warns when the model ended abnormally", {
  local_mocked_bindings(parafac = abnormal("parafac"), 
                        parafac2 = abnormal("parafac2"), .package = "cpfa")
  for (model in c("parafac", "parafac2")) {
     object <- replicated("binomial", model)
     object$descriptive <- NULL
     object$measure["fac.2svm", "acc", ] <- 2
     noplot(expect_warning(plotcpfa(object, nstart = 1, verbose = FALSE), 
                           class = "flagwarning"))
     object$measure["fac.1svm", "acc", ] <- 3
     noplot(expect_silent(quiet(plotcpfa(object, nstart = 1, 
                                         verbose = FALSE))))
  }
})

test_that("plotcpfa() warns when it compares mismatched cost settings", {
  dat <- makedata("pca")
  run <- function(nfac, method, y = dat$y, family = "binomial") {
    object <- splits(dat$x, y, "pca", nfac = nfac, method = method, 
                     family = family)
    noplot(count <- countwarnings(plotcpfa(object), "costwarning"))
    return(count)
  }
  expect_equal(run(1:2, c("PLR", "RDA")), 1)
  expect_equal(run(2, c("PLR", "RDA")), 0)
  expect_equal(run(1:2, c("RF", "RDA")), 0)
  expect_equal(run(1:2, c("PLR", "SVM")), 0)
  expect_equal(run(1:2, c("PLR", "RF"), dat$ynum, "gaussian"), 0)
  object <- splits(dat$x, dat$y, "pca", method = c("PLR", "RDA"))
  object$method <- tolower(object$method)
  noplot(expect_warning(plotcpfa(object), class = "costwarning"))
})

test_that("plotcpfa() rejects invalid input", {
  object <- replicated()
  expect_error(plotcpfa(1), "must be of class 'wrapcpfa'")
  expect_error(plotcpfa(object, cmeasure = "rmse"), "acceptable value")
  for (cmeasure in list(c("acc", "err"), c("acc", "acc"), character(0))) {
     expect_error(plotcpfa(object, cmeasure = cmeasure), "acceptable value")
  }
  expect_error(plotcpfa(object, cmode = 2:3), "only a single value")
  expect_error(plotcpfa(object, cmode = NA_real_), "must be a finite")
  expect_error(plotcpfa(object, meanvalue = 1), "must be of class 'logical'")
  expect_error(plotcpfa(object, cmode = 5), "must be 1, 2, or 3")
  expect_error(plotcpfa(replicated("gaussian"), cmeasure = "acc"), 
               "acceptable value")
  dat <- makedata("pca")
  object <- splits(dat$x, dat$y, "pca", light = TRUE)
  expect_error(plotcpfa(object), "'light' was TRUE")
})