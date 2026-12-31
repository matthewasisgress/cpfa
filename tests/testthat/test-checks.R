test_that("logicheck() accepts one logical value only", {
  expect_silent(logicheck(TRUE))
  expect_silent(logicheck(FALSE))
  align <- "TRUE"
  expect_error(logicheck(align), "'align' must be of class 'logical'")
  align <- c(TRUE, FALSE)
  expect_error(logicheck(align), "'align' must contain only a single value")
  expect_error(logicheck(NULL), "only a single value")
  align <- NA
  expect_error(logicheck(align), "'align' cannot be NA")
})

test_that("numcheck() accepts one finite number only", {
  expect_silent(numcheck(0))
  expect_silent(numcheck(-2.5))
  expect_silent(numcheck(3L))
  ratio <- "0.5"
  expect_error(numcheck(ratio), "'ratio' must be of class 'numeric'")
  ratio <- c(0.5, 0.6)
  expect_error(numcheck(ratio), "'ratio' must contain only a single value")
  for (ratio in list(Inf, -Inf, NaN, NA_real_)) {
     expect_error(numcheck(ratio), "'ratio' must be a finite number")
  }
})

test_that("kcvcheck() fills in folds and rejects folds that do not fit", {
  y <- rep(0:1, 10)
  folds <- kcvcheck(y = y, nfolds = NULL, parallel = FALSE, foldid = NULL)
  expect_equal(folds$nfolds, 10)
  expect_equal(as.numeric(table(folds$foldid)), rep(2, 10))
  foldid <- rep(1:4, 5)
  folds <- kcvcheck(y = y, nfolds = 4, parallel = FALSE, foldid = foldid)
  expect_identical(folds$foldid, foldid)
  expect_error(kcvcheck(rep(1, 9), 3, FALSE, NULL), "some variation")
  expect_error(kcvcheck(y, 2.5, FALSE, NULL), "must be an integer")
  expect_error(kcvcheck(y, 1, FALSE, NULL), "integer between 2 and")
  expect_error(kcvcheck(y, 21, FALSE, NULL), "integer between 2 and")
  expect_error(kcvcheck(y, 5, FALSE, foldid), "number of unique values equal")
  expect_error(kcvcheck(y, 5, "no", NULL), "must be of class 'logical'")
})

test_that("kcvcheck() finds the number of folds and checks each fold", {
  y <- rep(0:1, 10)
  foldid <- rep(1:4, 5)
  expect_equal(kcvcheck(y, NULL, FALSE, foldid)$nfolds, 4)
  expect_equal(kcvcheck(y[1:6], NULL, FALSE, NULL)$nfolds, 6)
  expect_false(kcvcheck(y, 4, NULL, foldid)$parallel)
  expect_identical(kcvcheck(factor(y), 4, FALSE, foldid)$foldid, foldid)
  expect_error(kcvcheck(factor(rep("a", 9)), 3, FALSE, NULL), "some variation")
  expect_error(kcvcheck(y, 3:4, FALSE, NULL), "only a single value")
  expect_error(kcvcheck(y, 4, FALSE, foldid[-1]), "length equal to")
  expect_error(kcvcheck(y, 4, FALSE, replace(foldid, 3, NA)), "missing values")
  expect_error(kcvcheck(y, 4, FALSE, foldid + 1), "from 1 to 'nfolds'")
})

test_that("gridcheck() accepts one or more finite numbers only", {
  for (alpha in list(0, 1:3, c(-1, 0.5))) {expect_silent(gridcheck(alpha))}
  for (alpha in list("1", TRUE, NULL, list(1), factor(1))) {
     expect_error(gridcheck(alpha), "'alpha' must be numeric")
  }
  alpha <- numeric(0)
  expect_error(gridcheck(alpha), "'alpha' must contain at least one value")
  for (value in c(NA, NaN, Inf, -Inf)) {
     alpha <- c(1, value)
     expect_error(gridcheck(alpha), "'alpha' must contain only finite")
  }
})

test_that("methcheck() returns valid methods once and in a fixed order", {
  expect_identical(methcheck(c("gbm", "Plr", "PLR"), "binomial"), 
                   c("PLR", "GBM"))
  expect_identical(methcheck(allmethods, "multinomial"), allmethods)
  expect_identical(methcheck(NULL, "binomial"), allmethods)
  expect_error(methcheck(c("PLR", "LDA"), "binomial"), "is not valid")
})

test_that("methcheck() leaves out RDA for a numeric response", {
  expect_warning(method <- methcheck(c("RDA", "PLR"), "gaussian"), 
                 "'RDA' was ignored")
  expect_identical(method, "PLR")
  expect_silent(method <- methcheck(allmethods, "gaussian", default = TRUE))
  expect_identical(method, regmethods)
  expect_silent(method <- methcheck(character(0), "gaussian"))
  expect_identical(method, regmethods)
  expect_error(methcheck("RDA", "gaussian"), "requires class labels")
})

test_that("famcheck() returns the full name of the family", {
  two <- factor(rep(0:1, 5))
  three <- factor(rep(0:2, 5))
  num <- c(1.5, 2, 7)
  families <- c("binomial", "multinomial", "gaussian")
  expect_identical(famcheck(two, "bin"), "binomial")
  expect_identical(famcheck(three, "MULTI"), "multinomial")
  expect_identical(famcheck(num, "g"), "gaussian")
  expect_identical(famcheck(c(1, 2, 1), "gaussian"), "gaussian")
  expect_warning(out <- famcheck(two, families), "Two classes detected")
  expect_identical(out, "binomial")
  expect_warning(out <- famcheck(three, families), "Three or more classes")
  expect_identical(out, "multinomial")
  expect_warning(out <- famcheck(num, families), "'y' is numeric")
  expect_identical(out, "gaussian")
})

test_that("famcheck() rejects a response that does not fit the family", {
  two <- factor(rep(0:1, 5))
  three <- factor(rep(0:2, 5))
  expect_error(famcheck(two, "poisson"), "must be a character value")
  expect_error(famcheck(two, NULL), "must not be NULL")
  expect_error(famcheck(c("a", "b"), c("bin", "gau")), "'factor' for class")
  expect_error(famcheck(c(1, 2), c("bin", "multi")), "'factor' for class")
  expect_error(famcheck(two, "gaussian"), "must be of class 'numeric'")
  expect_error(famcheck(c(1, NA), "gaussian"), "missing values")
  expect_error(famcheck(c(1, Inf), "gaussian"), "Inf values")
  expect_error(famcheck(c(2, 2), "gaussian"), "non-zero variance")
  expect_error(famcheck(c(0, 1), "binomial"), "must be of class 'factor'")
  expect_error(famcheck(factor(c(0, NA, 1)), "binomial"), "missing values")
  expect_error(famcheck(factor(c(1, 1)), "binomial"), "less than two unique")
  expect_error(famcheck(factor(c("a", "b")), "binomial"), "labels of 0 and 1")
  expect_error(famcheck(factor(c(0, 2)), "binomial"), "labels of 0 and 1")
  expect_error(famcheck(three, "binomial"), "exactly two classes")
  expect_error(famcheck(two, "multinomial"), "more than two classes")
})

test_that("factor levels must be in increasing order (bug 1)", {
  y <- rep(0:1, 5)
  expect_error(famcheck(factor(y, levels = 1:0), "binomial"), 
               "levels in increasing order")
  y <- rep(0:10, 2)
  expect_error(famcheck(factor(as.character(y)), "multinomial"), 
               "levels in increasing order")
  expect_identical(famcheck(factor(y), "multinomial"), "multinomial")
})

test_that("signcheck() warns unless weights are constrained to be positive", {
  expect_warning(signcheck("uncons"), class = "signwarning")
  expect_warning(signcheck("orthog"), "signs of these weights are arbitrary")
  expect_silent(signcheck("nonneg"))
  expect_silent(signcheck("monnon"))
  expect_silent(signcheck(NULL))
})

test_that("nonnegcheck() agrees with the constraints in package CMLS", {
  skip_if_not_installed("CMLS")
  constraints <- CMLS::const(print = FALSE)
  id <- grepl("non-negative", constraints[[2]])
  expect_identical(nonnegcheck(constraints[[1]]), id)
})

test_that("flagcheck() warns only when a model ended abnormally", {
  expect_silent(flagcheck(0, "parafac", 2))
  expect_silent(flagcheck(1, "parafac", 2))
  expect_silent(flagcheck(NULL, "parafac", 2))
  expect_warning(flagcheck(2, "parafac2", 3), class = "flagwarning")
  expect_warning(flagcheck(2, "parafac2", 3), "3 component\\(s\\) ended abn")
})

test_that("costcheck() warns only when cost settings are mismatched", {
  for (family in c("binomial", "multinomial")) {
     for (method in list(c("PLR", "RF"), c("RDA", "GBM"), allmethods)) {
        expect_warning(costcheck(method, family), class = "costwarning")
        expect_silent(costcheck(method, "gaussian"))
     }
     for (method in list("RF", "RDA", c("RF", "RDA"), "PLR", ensmethods)) {
        expect_silent(costcheck(method, family))
     }
  }
  expect_warning(costcheck(allmethods, "binomial"), "Input 'method' contains")
  expect_warning(costcheck(allmethods, c("binomial", "multinomial"), "object"), 
                 "Input 'object' contains")
})

test_that("scalehelper() keeps components with a much smaller scale", {
  set.seed(1)
  x <- matrix(rnorm(40), 10)
  for (ratio in c(1e-6, 1e-9, 1e-11)) {
     small <- x %*% diag(c(1, ratio, 1, ratio))
     out <- scalehelper(small, 2)
     expect_equal(out, scale(small), ignore_attr = TRUE)
     expect_equal(attr(out, "scaled:scale") / apply(small, 2, sd), rep(1, 4))
  }
})

test_that("scalehelper() sets a component without variance to zero", {
  set.seed(1)
  x <- matrix(rnorm(40), 10)
  expect_identical(scalehelper(x, 3), scale(x))
  x[, 2] <- 1e-18 * x[, 2]
  x[, 4] <- 1e-18 * x[, 4]
  out <- scalehelper(x, 3)
  expect_equal(out[, c(1, 3, 4)], scale(x[, c(1, 3, 4)]), ignore_attr = TRUE)
  expect_equal(out[, 2], rep(0, 10))
  expect_equal(attr(out, "scaled:scale")[2], Inf)
  x[, 1:3] <- 2
  expect_equal(scalehelper(x, 3)[, 1:3], matrix(0, 10, 3))
  expect_equal(scalehelper(0 * x, 4), 0 * x, ignore_attr = TRUE)
  small <- cbind(rnorm(10), 1e-4 * rnorm(10), 1e-12 * rnorm(10))
  for (units in c(1e-6, 1, 1e6)) {
     out <- scalehelper(units * small, 3)
     expect_equal(is.infinite(attr(out, "scaled:scale")), 
                  c(FALSE, FALSE, TRUE))
  }
})

test_that("foldhelper() draws random folds that can be used (bug 81)", {
  draw <- function(y, nfolds, ...) {
    set.seed(5)
    foldid <- foldhelper(y, nfolds, ...)
    return(list(foldid, runif(1)))
  }
  plain <- function(y, nfolds) {
    set.seed(5)
    foldid <- sample(rep(1:nfolds, length.out = length(y)))
    return(list(foldid, runif(1)))
  }
  many <- factor(rep(0:1, 25))
  expect_equal(draw(many, 5, least = 2), plain(many, 5))
  expect_equal(draw(1:50 + 0, 5, least = 2), plain(1:50, 5))
  for (n in 0:2) {
     few <- factor(rep(0:1, c(50 - n, n)), levels = 0:1)
     expect_equal(draw(few, 5, least = 2), plain(few, 5))
  }
  remain <- function(y, foldid) {
    sapply(sort(unique(foldid)), function(k) table(y[foldid != k]))
  }
  changed <- 0
  for (seed in 1:40) {
     for (least in 1:2) {
        y <- sample(factor(rep(0:2, c(40, least + 1, 4))))
        set.seed(seed)
        foldid <- foldhelper(y, nfolds = 4, least = least)
        expect_true(all(remain(y, foldid) >= least))
        expect_lte(diff(range(table(foldid))), 1)
        expect_equal(sort(unique(foldid)), 1:4)
        set.seed(seed)
        before <- sample(rep(1:4, length.out = length(y)))
        failed <- any(remain(y, before) < least)
        expect_equal(identical(foldid, before), !(failed))
        changed <- changed + failed
     }
  }
  expect_gt(changed, 10)
  y <- factor(rep(0:1, c(9, 3)))
  for (foldid in list(rep(1:3, 4), c(rep(1:3, 3), 1, 1, 2), 
                      rep(1:3, c(5, 4, 3)))) {
     expect_equal(foldhelper(y, 3, foldid, least = 2), foldid)
     for (least in 1:2) {
        if (min(remain(y, foldid)) >= least) {
          expect_equal(foldhelper(y, 3, foldid, least, 2), foldid)
        } else {
          expect_error(foldhelper(y, 3, foldid, least, 2), "too few")
        }
     }
  }
  few <- factor(rep(0:1, c(48, 2)))
  expect_error(foldhelper(few, 5, least = 2, required = 2), "too few")
  expect_length(foldhelper(few, 5, least = 1, required = 2), 50)
})

test_that("foldhelper() keeps two classes if all others are rare", {
  left <- function(y, foldid) {
    min(sapply(unique(foldid), function(k) length(unique(y[foldid != k]))))
  }
  changed <- 0
  for (counts in list(c(36, 1, 1), c(1, 37, 1), c(1, 1, 20, 1))) {
     y <- factor(rep(seq_along(counts), counts))
     for (seed in 1:20) {
        set.seed(seed)
        foldid <- foldhelper(y, nfolds = 2, required = 2)
        expect_gte(left(y, foldid), 2)
        expect_lte(diff(range(table(foldid))), 1)
        set.seed(seed)
        before <- sample(rep(1:2, length.out = length(y)))
        failed <- (left(y, before) < 2)
        expect_equal(identical(foldid, before), !(failed))
        changed <- changed + failed
     }
  }
  expect_gt(changed, 10)
  y <- factor(rep(1:3, c(4, 1, 1)))
  expect_error(foldhelper(y, 2, c(1, 1, 2, 2, 1, 1), required = 2), "too few")
  foldid <- c(1, 1, 2, 2, 1, 2)
  expect_equal(foldhelper(y, 2, foldid, required = 2), foldid)
  expect_error(foldhelper(y, 2, foldid, required = 3), "too few")
})

test_that("foldhelper() keeps different values of a numeric response", {
  y <- replace(numeric(30), 1:2, c(-1, 2))
  constant <- function(foldid) {
    any(sapply(1:3, function(k) all(y[foldid != k] == 0)))
  }
  changed <- 0
  for (seed in 1:40) {
     set.seed(seed)
     foldid <- foldhelper(y, nfolds = 3, required = 2)
     expect_false(constant(foldid))
     expect_equal(as.numeric(table(foldid)), rep(10, 3))
     set.seed(seed)
     before <- sample(rep(1:3, length.out = 30))
     expect_equal(identical(foldid, before), !(constant(before)))
     changed <- changed + constant(before)
  }
  expect_gt(changed, 5)
  foldid <- replace(rep(1:3, 10), 1:2, 1)
  expect_error(foldhelper(y, 3, foldid, required = 2), "only one value")
  expect_equal(foldhelper(y, 3, foldid), foldid)
  y[1] <- 0
  expect_error(foldhelper(y, 3, required = 2), "only one value")
})
