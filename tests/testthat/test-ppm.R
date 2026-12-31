handauc <- 
  function(score, pos) 
{
    pairs <- outer(score[pos], score[!(pos)], "-")
    return(mean((pairs > 0) + 0.5 * (pairs == 0)))
}

handap <- 
  function(score, pos) 
{
    total <- before <- 0
    for (cut in sort(unique(score), decreasing = TRUE)) {
       recall <- mean(score[pos] >= cut)
       total <- total + (recall - before) * mean(pos[score >= cut])
       before <- recall
    }
    return(total)
}

known <- c(1, 0, 1, 1, 0, 0, 1, 0)
prob <- c(0.9, 0.8, 0.8, 0.35, 0.35, 0.1, 0.65, 0.25)

test_that("ppm() is correct for two classes", {
  out <- ppm(known, prob, nbins = 2)
  expect_named(out, c("auc", "ap", "logloss", "brier", "ece"))
  expect_equal(out$auc, 13 / 16)
  expect_equal(out$ap, 0.25 * (1 + 2 / 3 + 3 / 4 + 4 / 6))
  right <- c(0.9, 0.2, 0.8, 0.35, 0.65, 0.9, 0.65, 0.75)
  expect_equal(out$logloss, -mean(log(right)))
  expect_equal(out$brier, mean((known - prob)^2))
  low <- prob <= 0.5
  gaps <- c(mean(known[low]) - mean(prob[low]), 
            mean(known[!(low)]) - mean(prob[!(low)]))
  expect_equal(out$ece, mean(abs(gaps)))
})

test_that("ppm() uses bins of equal width for the calibration error", {
  x <- c(1, 0, 1, 1, 0, 1, 0, 1)
  y <- c(0, 0, 0.25, 0.5, 0.75, 0.75, 1, 1)
  for (nbins in c(1, 2, 4, 5)) {
     bins <- cut(y, 0:nbins / nbins, include.lowest = TRUE)
     gaps <- tapply(x - y, bins, sum)
     expect_equal(ppm(x, y, nbins = nbins)$ece, 
                  sum(abs(gaps), na.rm = TRUE) / 8)
  }
  y <- rbind(c(0.5, 0.3, 0.2), c(0.2, 0.7, 0.1), c(0.1, 0.1, 0.8), 
             c(0.4, 0.35, 0.25), c(0, 0, 1))
  gaps <- c(0.5 - 1 + 0.4 - 1, 0.7, 0.8 - 1 + 1 - 1)
  expect_equal(ppm(c(0, 2, 2, 0, 2), y, level = 0:2, nbins = 4)$ece, 
               (abs(gaps[1]) + abs(gaps[2]) + abs(gaps[3])) / 5)
})

test_that("ppm() works for a class with one observation", {
  out <- ppm(c(0, 0, 1), c(0.2, 0.4, 0.3))
  expect_equal(c(out$auc, out$ap), c(0.5, 0.5))
  out <- ppm(c(1, 0, 1), c(0.2, 0.4, 0.5))
  expect_equal(c(out$auc, out$ap), c(0.5, 0.5 + 0.5 * 2 / 3))
  y <- cbind("0" = 0.3, "1" = 0.7)
  out <- ppm(1, y, level = 0:1)
  expect_equal(out$brier, 0.09)
  expect_equal(out$logloss, -log(0.7))
})

test_that("ppm() agrees with direct definitions for random input", {
  set.seed(1)
  for (i in 1:20) {
     x <- c(0, 1, rbinom(28, 1, 0.4))
     y <- round(runif(30), sample(1:3, 1))
     out <- ppm(x, y)
     expect_equal(out$auc, handauc(y, x == 1))
     expect_equal(out$ap, handap(y, x == 1))
  }
})

test_that("ppm() is correct for three classes", {
  set.seed(2)
  x <- rep(0:2, times = c(12, 8, 10))
  y <- matrix(rexp(90), 30)
  y <- y / rowSums(y)
  auc <- sapply(1:3, function(k) handauc(y[, k], x == k - 1))
  ap <- sapply(1:3, function(k) handap(y[, k], x == k - 1))
  out <- ppm(x, y)
  expect_equal(out$auc, mean(auc))
  expect_equal(out$ap, mean(ap))
  expect_equal(out$logloss, -mean(log(y[cbind(1:30, x + 1)])))
  expect_equal(out$brier, mean(rowSums((y - outer(x, 0:2, "=="))^2)))
  prior <- c(0.5, 0.2, 0.3)
  expect_equal(ppm(x, y, prior = prior)$auc, sum(prior * auc))
  expect_equal(ppm(x, y, prior = prior)$ap, sum(prior * ap))
  expect_equal(ppm(x, y, prior = c(0, 0.5, 0.5))$ap, mean(ap[2:3]))
  expect_equal(ppm(x, y, prior = c(1, 0, 0))$auc, auc[1])
  expect_error(ppm(x, y, prior = c(-0.2, 0.6, 0.6)), "between 0")
  pairs <- NULL
  for (i in 0:2) {
     for (j in setdiff(0:2, i)) {
        ids <- x %in% c(i, j)
        pairs <- c(pairs, handauc(y[ids, i + 1], x[ids] == i))
     }
  }
  expect_equal(ppm(x, y, multi = "ovo")$auc, mean(pairs))
  conf <- apply(y, 1, max)
  hit <- max.col(y) == x + 1
  bins <- ceiling(conf * 10)
  gaps <- sapply(split(hit - conf, bins), sum)
  expect_equal(out$ece, sum(abs(gaps)) / 30)
})

test_that("ppm() gives ideal values for perfect probabilities", {
  out <- ppm(known, known)
  expect_equal(as.numeric(out), c(1, 1, 0, 0, 0))
  out <- ppm(known, 1 - known)
  expect_equal(c(out$auc, out$brier, out$ece), c(0, 1, 1))
  expect_true(is.finite(out$logloss))
  expect_equal(ppm(known, rep(0.5, 8))$auc, 0.5)
})

test_that("ppm() accepts one column, two columns, and all kinds of labels", {
  hand <- ppm(known, prob)
  expect_equal(ppm(known, cbind(1 - prob, prob)), hand)
  expect_equal(ppm(factor(known), prob), hand)
  expect_equal(ppm(known + 1, prob), hand)
  expect_equal(ppm(known * 5, prob), hand)
  expect_equal(ppm(known, cbind(a = 1 - prob, "0" = prob)), hand)
  expect_equal(ppm(known, array(prob, 8)), hand)
  y <- data.frame(yes = prob, no = 1 - prob)
  x <- factor(c("no", "yes")[known + 1])
  expect_equal(ppm(x, y), hand)
  expect_equal(ppm(x, y, level = c("no", "yes")), hand)
  level <- structure(c("no", "yes"), class = c("labels", "character"))
  expect_equal(ppm(x, y, level = level), hand)
})

test_that("ppm() returns NaN when a class is missing", {
  out <- ppm(c(0, 0, 0), c(0.2, 0.4, 0.1))
  expect_true((is.nan(out$auc)) && (is.nan(out$ap)))
  expect_equal(out$brier, mean(c(0.2, 0.4, 0.1)^2))
  y <- matrix(c(0.6, 0.3, 0.3, 0.6, 0.1, 0.1), 2)
  expect_true(is.nan(ppm(0:1, y)$auc))
  expect_error(ppm(c(1, 2), y), "same number of classes")
  expect_true(is.finite(ppm(c(1, 2), y, level = 0:2)$logloss))
})

test_that("a class with a prior of zero does not count in ppm()", {
  set.seed(3)
  x <- rep(0:1, times = c(12, 8))
  y <- matrix(rexp(60), 20)
  y <- y / rowSums(y)
  out <- ppm(x, y, level = 0:2, prior = c(0.3, 0.7, 0))
  auc <- sapply(1:2, function(k) handauc(y[, k], x == k - 1))
  ap <- sapply(1:2, function(k) handap(y[, k], x == k - 1))
  expect_equal(out$auc, sum(c(0.3, 0.7) * auc))
  expect_equal(out$ap, sum(c(0.3, 0.7) * ap))
  expect_true(is.nan(ppm(x, y, level = 0:2)$auc))
})

test_that("ppm() rejects invalid input", {
  expect_error(ppm(c("a", "b"), c(0.1, 0.2)), "'x' must be of class")
  expect_error(ppm(0:1, c("a", "b")), "numeric vector")
  expect_error(ppm(0:1, data.frame(no = c("a", "b"), yes = 0:1)), "data")
  expect_error(ppm(rep(0:1, 4), array(0.5, c(2, 2, 2))), "two dimensions")
  expect_error(ppm(numeric(0), matrix(0, 0, 2), level = 0:1), "at least one")
  expect_error(ppm(c(0, NA), c(0.1, 0.2)), "'x' cannot contain missing")
  expect_error(ppm(c(0, Inf), c(0.1, 0.2)), "'x' cannot contain infinite")
  expect_error(ppm(0:1, c(0.1, NA)), "'y' cannot contain missing")
  expect_error(ppm(0:1, c(0.1, 0.2, 0.3)), "number of observations")
  expect_error(ppm(0:1, c(0.1, 1.2)), "between 0 and 1")
  expect_error(ppm(0:1, c(-0.1, 0.5)), "between 0 and 1")
  expect_error(ppm(0:1, matrix(0.4, 2, 2)), "sum to 1")
  expect_error(ppm(0:1, cbind(c(0.4, 0.5), 0.5)), "sum to 1")
  expect_error(ppm(0:1, c(0.1, 0.2), level = 0:2), "as many values")
  expect_error(ppm(0:1, c(0.1, 0.2), level = c(0, 0)), "duplicate")
  expect_error(ppm(c(0, 0), c(0.1, 0.2), level = c(0, NA)), 
               "'level' cannot contain missing")
  expect_error(ppm(0:1, c(0.1, 0.2), level = 1:2), "missing from input")
  expect_error(ppm(0:1, c(0.1, 0.2), prior = c(1, 1)), "sum to 1")
  expect_error(ppm(0:1, c(0.1, 0.2), prior = "a"), "'prior' must be of class")
  expect_error(ppm(0:1, c(0.1, 0.2), prior = 1), "as many values")
  expect_error(ppm(0:1, c(0.1, 0.2), prior = c(2, -1)), "between 0")
  expect_error(ppm(0:1, c(0.1, 0.2), prior = c(0.5, NA)), 
               "'prior' cannot contain missing")
  expect_error(ppm(0:1, c(0.1, 0.2), level = c(TRUE, FALSE)), "'level' must")
  expect_error(ppm(0:1, c(0.1, 0.2), nbins = 2.5), "integer value")
  expect_error(ppm(0:1, c(0.1, 0.2), nbins = 0), "integer value")
})

test_that("ppm.all() applies ppm() to each set of probabilities", {
  probs <- list(a = prob, b = cbind(1 - known, known))
  out <- ppm.all(probs, known)
  expect_equal(rownames(out), c("a", "b"))
  expect_equal(out["a", ], ppm(known, prob), ignore_attr = TRUE)
  expect_equal(out["b", "auc"], 1)
  expect_equal(ppm.all(data.frame(a = prob), known, nbins = 2)$ece, 
               ppm(known, prob, nbins = 2)$ece)
  expect_error(ppm.all(prob, known), "'list', 'data.frame', or 'wrapcpfa'")
  expect_error(ppm.all(probs), "'y' must be provided")
  expect_equal(ppm.all(unname(probs), known), out, ignore_attr = TRUE)
  for (labels in list(c("a", "a"), c("", ""))) {
     expect_error(ppm.all(setNames(probs, labels), known), "unique names")
  }
  expect_error(ppm.all(list(), known), "at least one set")
  expect_error(ppm.all(data.frame(a = prob)[, 0], known), "at least one set")
})

test_that("ppm.all() works for output from predict()", {
  for (family in c("binomial", "multinomial")) {
     fit <- tuned(family)
     prob <- predict(fit$object, newdata = fit$newx, type = "prob")
     out <- ppm.all(prob, fit$newy)
     expect_equal(rownames(out), names(prob))
     expect_equal(out["fac.2rf", ], ppm(fit$newy, prob$fac.2rf), 
                  ignore_attr = TRUE)
     expect_true(all(out[paste0("fac.2", tolower(allmethods)), "auc"] > 0.5))
  }
})

test_that("ppm.all() uses the probabilities of each model from cpfa()", {
  skip_on_cran()
  for (model in c("parafac", "parafac2", "pca")) {
     family <- "binomial"
     if (model == "pca") {family <- "multinomial"}
     dat <- makedata(model, nclass = 2 + (model == "pca"))
     object <- splits(dat$x, dat$y, model, method = allmethods, 
                      family = family)
     out <- ppm.all(object)
     expect_named(out, c("mean", "median", "sd", "measure"))
     expect_equal(rownames(out$mean), rownames(object$measure))
     expect_equal(out$mean, apply(out$measure, 1:2, mean))
     expect_equal(out$median, apply(out$measure, 1:2, median))
     expect_equal(out$sd, apply(out$measure, 1:2, sd))
     for (i in 1:3) {
        known <- dat$y[object$testIDs[[i]]]
        prob <- directall(object, i)
        for (name in names(prob)) {
           p <- prob[[name]]
           if (ncol(p) == 1) {
             pos <- known == "1"
             auc <- handauc(p[, 1], pos)
             ap <- handap(p[, 1], pos)
             brier <- mean((pos - p[, 1])^2)
           } else {
             auc <- mean(sapply(1:3, function(k) {
                           handauc(p[, k], known == k - 1)}))
             ap <- mean(sapply(1:3, function(k) {
                          handap(p[, k], known == k - 1)}))
             brier <- mean(rowSums((p - outer(known, 0:2, "=="))^2))
           }
           expect_equal(out$measure[name, c("auc", "ap", "brier"), i], 
                        c(auc, ap, brier), ignore_attr = TRUE, 
                        label = paste(model, i, name))
        }
     }
  }
})

test_that("ppm.all() uses the class labels of output from cpfa()", {
  object <- aligned()
  expect_silent(out <- ppm.all(object, nbins = 1))
  expect_warning(other <- ppm.all(object, level = c("1", "0"), nbins = 1), 
                 "'level' is ignored")
  expect_equal(other, out)
  prob <- enscpfa(object)$prob
  bysplit <- function(...) {
    sapply(1:3, function(i) {
             known <- object$y[object$testIDs[[i]]]
             return(unlist(ppm(known, prob[[i]]$fac.2svm, ...)))})
  }
  hand <- bysplit(nbins = 1)
  expect_equal(out$measure["fac.2svm", , ], hand, ignore_attr = TRUE)
  expect_false(isTRUE(all.equal(hand, bysplit())))
})

test_that("ppm.all() and enscpfa() warn about SVM from earlier versions", {
  object <- aligned()
  object$priorweights <- NULL
  expect_warning(ppm.all(object), "earlier version")
  expect_warning(enscpfa(object), "earlier version")
  expect_silent(enscpfa(object, method = "PLR"))
  object$method <- "PLR"
  expect_silent(ppm.all(object))
  expect_silent(enscpfa(replicated("gaussian")))
})

test_that("ppm.all() leaves out undefined measures from the summary", {
  object <- withoutclass(aligned("multinomial"))
  out <- ppm.all(object, multi = "ovo")
  expect_true(all(is.nan(out$measure[, "auc", 1])))
  expect_equal(out$mean[, "auc"], rowMeans(out$measure[, "auc", 2:3]))
  expect_equal(out$sd[, "auc"], apply(out$measure[, "auc", 2:3], 1, sd))
  expect_equal(out$mean[, "brier"], rowMeans(out$measure[, "brier", ]))
  expect_error(ppm.all(replicated("gaussian")), "only available for class")
})