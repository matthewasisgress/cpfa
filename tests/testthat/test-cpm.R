known <- c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
predicted <- c(1, 1, 1, 0, 1, 1, 0, 0, 0, 0)

test_that("cpm() is correct for two classes", {
  out <- cpm(known, predicted)
  expect_equal(unname(out$cm), matrix(c(4, 1, 2, 3), 2))
  expect_equal(dimnames(out$cm), list(c("0", "1"), c("0", "1")))
  hand <- data.frame(err = 3 / 10, acc = 7 / 10, tpr = 3 / 4, fpr = 2 / 6, 
                     tnr = 4 / 6, fnr = 1 / 4, ppv = 3 / 5, npv = 4 / 5, 
                     fdr = 2 / 5, fom = 1 / 5, fs = 2 * 3 / (2 * 3 + 2 + 1))
  expect_equal(out$class.eval, hand)
})

test_that("cpm() uses the weight in argument 'fbeta'", {
  fs <- cpm(known, predicted, fbeta = 2)$class.eval$fs
  expect_equal(fs, 5 * 3 / (5 * 3 + 4 * 1 + 2))
  expect_error(cpm(known, predicted, fbeta = 1:2), "single real number")
  expect_error(cpm(known, predicted, fbeta = "1"), "single real number")
})

test_that("cpm() averages over three classes, with or without 'prior'", {
  x <- rep(0:2, times = c(5, 4, 3))
  y <- c(0, 0, 0, 1, 2, 1, 1, 1, 0, 2, 2, 1)
  tpr <- c(3 / 5, 3 / 4, 2 / 3)
  fpr <- c(1 / 7, 2 / 8, 1 / 9)
  ppv <- c(3 / 4, 3 / 5, 2 / 3)
  npv <- c(6 / 8, 6 / 7, 8 / 9)
  priors <- list(NULL, c(0.5, 0.3, 0.2), c(0, 0.5, 0.5), c(1, 0, 0))
  for (prior in priors) {
     w <- prior
     if (is.null(prior)) {w <- rep(1 / 3, 3)}
     hand <- c(4 / 12, 8 / 12, sum(w * tpr), sum(w * fpr), sum(w * (1 - fpr)), 
               sum(w * (1 - tpr)), sum(w * ppv), sum(w * npv), 
               sum(w * (1 - ppv)), sum(w * (1 - npv)))
     hand <- c(hand, 2 * hand[7] * hand[3] / (hand[7] + hand[3]))
     out <- cpm(x, y, prior = prior)
     expect_equal(as.numeric(out$class.eval), hand)
     expect_equal(unname(out$cm), unclass(unname(table(x, y))), 
                  ignore_attr = TRUE)
  }
})

test_that("cpm() gives the same values for all kinds of labels", {
  hand <- cpm(known, predicted)$class.eval
  expect_equal(cpm(known + 1, predicted + 1)$class.eval, hand)
  expect_equal(cpm(as.integer(known), predicted)$class.eval, hand)
  expect_equal(cpm(factor(known), factor(predicted))$class.eval, hand)
  labels <- c("no", "yes")
  x <- factor(labels[known + 1])
  y <- factor(labels[predicted + 1])
  expect_equal(cpm(x, y)$class.eval, hand)
  expect_equal(cpm(x, y, level = labels)$class.eval, hand)
})

test_that("cpm() matches a factor to numeric labels (bug 6)", {
  hand <- cpm(known, predicted)$class.eval
  expect_equal(cpm(factor(known), predicted)$class.eval, hand)
  expect_equal(cpm(known, factor(predicted))$class.eval, hand)
  expect_equal(cpm(factor(known + 1), predicted + 1)$class.eval, hand)
  expect_equal(cpm(factor(known + 1), predicted)$class.eval, hand)
  expect_equal(cpm(known, factor(predicted + 1))$class.eval, hand)
  expect_equal(cpm(factor(known, labels = c("no", "yes")), 
                   predicted)$class.eval, hand)
  thirds <- c(1 / 3, 2 / 3)
  expect_equal(cpm(factor(thirds[known + 1]), 
                   thirds[predicted + 1])$class.eval, hand)
})

test_that("cpm() reports undefined values when a class is missing", {
  out <- cpm(c(0, 0, 0), c(0, 1, 0), level = 0:1)$class.eval
  expect_equal(out$acc, 2 / 3)
  expect_equal(out$fpr, 1 / 3)
  expect_true(is.nan(out$tpr))
  expect_error(cpm(c(0, 0), c(0, 0)), "only one unique value")
  out <- cpm(c(0, 0), c(0, 0), level = 0:2)
  expect_equal(dim(out$cm), c(3, 3))
  expect_equal(out$class.eval$acc, 1)
})

test_that("F-score is zero if there are no true positives", {
  out <- cpm(c(0, 0, 1, 1), c(1, 1, 0, 0), fbeta = 2)$class.eval
  expect_equal(c(out$tpr, out$ppv, out$fs), c(0, 0, 0))
  out <- cpm(c(0, 1, 2, 2), c(1, 2, 0, 0), level = 0:2)$class.eval
  expect_equal(c(out$tpr, out$ppv, out$fs), c(0, 0, 0))
  out <- cpm(c(0, 0, 1, 1), rep(0, 4), level = 0:1)$class.eval
  expect_true(is.nan(out$ppv))
  expect_true(is.nan(out$fs))
})

test_that("a class with a prior of zero does not count in cpm() (bug 77)", {
  x <- c(0, 1, 0, 1, 1)
  y <- c(0, 1, 1, 1, 0)
  out <- cpm(x, y, level = 0:2, prior = c(0.5, 0.5, 0))$class.eval
  hand <- c(tpr = 1 / 2 + 2 / 3, fpr = 1 / 3 + 1 / 2, tnr = 2 / 3 + 1 / 2, 
            fnr = 1 / 2 + 1 / 3, ppv = 1 / 2 + 2 / 3, npv = 2 / 3 + 1 / 2, 
            fdr = 1 / 2 + 1 / 3, fom = 1 / 3 + 1 / 2) / 2
  expect_equal(unlist(out[names(hand)]), hand)
  expect_equal(out$fs, 7 / 12)
  expect_true(is.nan(cpm(x, y, level = 0:2)$class.eval$tpr))
})

test_that("cpm() does not drop labels that are missing from 'level' (bug 9)", {
  expect_error(cpm(c(0, 1, 2), c(0, 1, 1), level = 0:1), "missing from")
  expect_error(cpm(c(0, 1, 1), c(0, 1, 2), level = 0:1), "missing from")
})

test_that("cpm() rejects invalid input", {
  expect_error(cpm(letters[1:2], 0:1), "'x' must be of class")
  expect_error(cpm(0:1, letters[1:2]), "'y' must be of class")
  expect_error(cpm(c(0, NA), 0:1), "'x' cannot contain missing")
  expect_error(cpm(0:1, c(0, NA)), "'y' cannot contain missing")
  expect_error(cpm(c(0, Inf), 0:1), "'x' cannot contain infinite")
  expect_error(cpm(0:1, c(0, -Inf)), "'y' cannot contain infinite")
  expect_error(cpm(0:1, 0:2), "same length")
  expect_error(cpm(numeric(0), numeric(0), level = 0:1), "at least one value")
  expect_error(cpm(0:1, 0:1, level = 0), "two or more values")
  expect_error(cpm(0:1, 0:1, level = c(TRUE, FALSE)), "'level' must be of")
  for (x in list(0:1, factor(0:1))) {
     expect_error(cpm(x, 0:1, level = list(0, 1)), "'level' must be of")
     expect_error(cpm(x, 0:1, level = "0"), "two or more values")
     expect_error(cpm(x, 0:1, level = c("0", "1", "1")), "duplicate values")
     expect_error(cpm(x, 0:1, level = c("0", "1", NA)), 
                  "'level' cannot contain missing")
  }
  for (fbeta in list("1", 1:2, numeric(0), NA)) {
     expect_error(cpm(0:1, 0:1, fbeta = fbeta), "single real number")
  }
  for (fbeta in c(0, -1, Inf, NaN, NA_real_)) {
     expect_error(cpm(0:1, 0:1, fbeta = fbeta), "greater than zero")
  }
  expect_error(cpm(0:1, 0:1, prior = "1"), "'prior' must be of class")
  expect_error(cpm(0:1, 0:1, prior = 1), "number of classes")
  expect_error(cpm(0:1, 0:1, prior = c(1.5, -0.5)), "between 0")
  expect_error(cpm(0:1, 0:1, prior = c(1.5, 0.5)), "between 0")
  expect_error(cpm(0:1, 0:1, prior = c(0.5, NA)), 
               "'prior' cannot contain missing")
  expect_error(cpm(0:1, 0:1, prior = c(0.5, 0.4)), "sum to 1")
  expect_error(cpm(0:2, 0:2, prior = c(-0.2, 0.6, 0.6)), "between 0")
})

test_that("cpm.all() applies cpm() to each column", {
  x <- data.frame(a = predicted, b = known, c = 1 - known)
  out <- cpm.all(x, known)
  expect_equal(rownames(out$cpms), c("a", "b", "c"))
  expect_equal(names(out$cm.list), c("a", "b", "c"))
  expect_equal(out$cpms["a", ], cpm(known, predicted)$class.eval, 
               ignore_attr = TRUE)
  expect_equal(out$cpms$acc, c(0.7, 1, 0))
  expect_equal(unname(out$cm.list$b), matrix(c(6, 0, 0, 4), 2))
  two <- cpm.all(x, known, fbeta = 2)
  expect_equal(two$cpms["a", "fs"], 5 * 3 / (5 * 3 + 4 * 1 + 2))
})

test_that("cpm.all() accepts factors in 'x' (bug 15)", {
  x <- data.frame(a = predicted, b = known)
  xfac <- data.frame(a = factor(predicted), b = factor(known))
  expect_equal(cpm.all(xfac, known), cpm.all(x, known))
})

test_that("cpm.all() rejects invalid input", {
  x <- data.frame(a = predicted)
  expect_error(cpm.all(predicted, known), "'data.frame'")
  expect_error(cpm.all(x, factor(known)), "'y' must be of class 'numeric' or")
  expect_error(cpm.all(x, known[-1]), "one row for each value")
  expect_error(cpm.all(x[, 0, drop = FALSE], known), "at least one column")
  expect_error(cpm.all(setNames(cbind(x, x), c("a", "a")), known), 
               "unique column names")
  text <- c("0", "1")
  for (bad in list(data.frame(a = text), data.frame(a = 0:1, b = text))) {
     expect_error(cpm.all(bad, 0:1), "'x' must only contain columns")
  }
  expect_error(cpm.all(data.frame(a = c(NA, 1)), 0:1), 
               "'x' cannot contain missing")
  expect_error(cpm.all(data.frame(a = 0:1), c(NA, 1)), 
               "'y' cannot contain missing")
  expect_error(cpm.all(data.frame(a = 0:1, b = c(Inf, 1)), 0:1), 
               "'x' cannot contain infinite")
  expect_error(cpm.all(data.frame(a = 0:1), c(Inf, 1)), 
               "'y' cannot contain infinite")
})

test_that("labmatch() converts factor levels to the labels of 'ref'", {
  expect_equal(labmatch(factor(c("1", "2", "1")), 1:2), c(1, 2, 1))
  expect_equal(labmatch(factor(c("1", "2", "1")), 0:1), c(0, 1, 0))
  expect_equal(labmatch(factor(c("a", "b", "a")), 0:1), c(0, 1, 0))
  expect_equal(labmatch(factor(c("a", "b")), c("a", "b")), c("a", "b"))
  expect_equal(labmatch(factor(c("1", "a")), 0:1), c(0, 1))
  expect_equal(labmatch(factor(c("1", "a")), c(1, 1)), c("1", "a"))
  expect_equal(labmatch(factor(c(1, 2)), c(1, 1)), c(1, 2))
  expect_equal(labmatch(factor(c(1, 2, 3)), c(1, 2, 7)), c(1, 2, 3))
  expect_identical(labmatch(factor(c(0.1, 1 / 3)), c(1 / 3, 0.1)), 
                   c(0.1, 1 / 3))
})