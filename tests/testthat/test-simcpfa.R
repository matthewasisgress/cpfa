simulate <- 
  function(...) 
{
    arg <- list(arraydim = c(5, 4, 60), nfac = 2, nclass = 2, nreps = 5, 
                onreps = 2, corresp = c(0.3, 0.3), modes = 3)
    arg[names(list(...))] <- list(...)
    return(do.call(simcpfa, arg))
}

test_that("simcpfa() builds data from the weights that it returns", {
  set.seed(1)
  dat <- simulate()
  expect_equal(dim(dat$X), c(5, 4, 60))
  expect_equal(dat$X - dat$Emat, outersum(dat[c("Amat", "Bmat", "Cmat")]))
  expect_equal(levels(dat$y), c("0", "1"))
  dat <- simulate(arraydim = c(5, 4, 3, 60), modes = 4, nclass = 3)
  weights <- dat[c("Amat", "Bmat", "Cmat", "Dmat")]
  expect_equal(dat$X - dat$Emat, outersum(weights))
  expect_equal(levels(dat$y), c("0", "1", "2"))
  dat <- simulate(arraydim = c(60, 7), modes = 2, model = "pca")
  expect_equal(dat$X - dat$Emat, dat$Bmat %*% t(dat$Amat))
})

test_that("simcpfa() builds Parafac2 data from the weights that it returns", {
  set.seed(2)
  nrows <- rep(4:6, 20)
  dat <- simulate(model = "parafac2", pf2num = nrows)
  expect_equal(sapply(dat$X, nrow), nrows)
  for (k in c(1, 60)) {
     expected <- dat$Amat[[k]] %*% diag(dat$Cmat[k, ]) %*% t(dat$Bmat)
     expect_equal(dat$X[[k]] - dat$Emat[[k]], expected)
     expect_equal(crossprod(dat$Amat[[k]]), crossprod(dat$Gmat))
  }
  dat <- simulate(arraydim = c(5, 4, 3, 60), modes = 4, model = "parafac2", 
                  pf2num = nrows)
  for (k in 1:60) {
     left <- dat$Amat[[k]] %*% diag(dat$Dmat[k, ])
     expect_equal(dat$X[[k]] - dat$Emat[[k]], 
                  outersum(list(left, dat$Bmat, dat$Cmat)))
  }
  dat <- simulate(model = "parafac2", pf2num = rep(2, 60))
  expect_type(dat$X, "list")
  expect_equal(sapply(dat$X, dim), matrix(c(2, 4), 2, 60))
  one <- simulate(model = "parafac2", pf2num = rep(2, 60), Amat = dat$Amat)
  expect_identical(one$Amat, dat$Amat)
})

test_that("simcpfa() works with one component", {
  set.seed(3)
  for (model in c("parafac", "parafac2")) {
     dat <- simulate(model = model, nfac = 1, corresp = 0.4, 
                     pf2num = if (model == "parafac2") {rep(5, 60)})
     expect_equal(ncol(dat$Cmat), 1)
     expect_equal(length(dat$y), 60)
  }
  dat <- simulate(nfac = 1, corresp = 0.4, smethod = "eigende")
  expect_equal(dim(dat$Cmat), c(60, 1))
  dat <- simulate(model = model, nfac = 1, corresp = 0.4, modes = 4, 
                  pf2num = rep(5, 60), arraydim = c(5, 4, 3, 60))
  left <- dat$Amat[[7]] * dat$Dmat[7, ]
  expect_equal(dat$X[[7]] - dat$Emat[[7]], 
               outersum(list(left, dat$Bmat, dat$Cmat)))
})

test_that("simcpfa() gives the same data for the same seed", {
  set.seed(4)
  one <- simulate()
  set.seed(4)
  expect_identical(simulate(), one)
})

test_that("simcpfa() reaches target correlations and class proportions", {
  set.seed(5)
  props <- c(0.2, 0.3, 0.5)
  corrpred <- matrix(c(1, 0.4, 0.4, 1), 2)
  dat <- simulate(arraydim = c(3, 3, 5001), nclass = 3, props = props, 
                  corresp = c(0.5, 0.2), corrpred = corrpred, 
                  meanpred = c(2, -1), smethod = "eigende")
  y <- as.numeric(dat$y) - 1
  expect_equal(as.numeric(cor(dat$Cmat, y)), c(0.5, 0.2), tolerance = 0.1)
  expect_equal(cor(dat$Cmat), corrpred, tolerance = 0.1)
  expect_equal(colMeans(dat$Cmat), c(2, -1), tolerance = 0.1)
  expect_equal(as.numeric(table(y)) / 5001, props, tolerance = 0.01)
  expect_equal(levels(dat$y), c("0", "1", "2"))
  dat <- simulate(arraydim = c(3, 3, 2000), nreps = 60, onreps = 4)
  y <- as.numeric(dat$y) - 1
  expect_equal(as.numeric(cor(dat$Cmat, y)), c(0.3, 0.3), tolerance = 0.2)
})

test_that("simcpfa() uses the means in 'meanpred'", {
  set.seed(5)
  for (s in list(list(smethod = "logistic"), list(smethod = "eigende"), 
                 list(family = "gaussian"))) {
     arg <- c(s, list(arraydim = c(3, 3, 5000), meanpred = c(2, -1)))
     expect_equal(colMeans(do.call(simulate, arg)$Cmat), c(2, -1), 
                  tolerance = 0.05)
  }
})

test_that("simcpfa() reaches class proportions with logistic regression", {
  set.seed(5)
  dat <- simulate(arraydim = c(3, 3, 3000), props = c(0.2, 0.8), 
                  family = "binomial")
  expect_equal(levels(dat$y), c("0", "1"))
  expect_equal(mean(dat$y == "1"), 0.8, tolerance = 0.1)
  props <- c(0.1, 0.2, 0.7)
  dat <- simulate(arraydim = c(3, 3, 3000), nclass = 3, props = props, 
                  family = "multi")
  expect_equal(levels(dat$y), c("0", "1", "2"))
  expect_equal(as.numeric(table(dat$y)) / 3000, props, tolerance = 0.3)
})

test_that("simcpfa() warns when all labels in a replication are equal", {
  set.seed(5)
  small <- function(...) simulate(arraydim = c(3, 3, 8), ...)
  expect_warning(dat <- small(props = c(0.8, 0.2), nreps = 50), 
                 "zero variance")
  expect_equal(levels(dat$y), c("0", "1"))
  expect_warning(expect_error(small(props = c(1 - 1e-6, 1e-6)), 
                              "Failed to simulate class labels"), 
                 "zero variance")
})

test_that("simcpfa() simulates labels for each class", {
  small <- function(nobs = 12, ...) {
    simulate(arraydim = c(3, 3, nobs), nclass = 3, props = c(0.8, 0.1, 0.1), 
             ...)
  }
  set.seed(5)
  for (smethod in c("logistic", "eigende")) {
     for (i in 1:20) {
        dat <- suppressWarnings(small(smethod = smethod))
        expect_equal(levels(dat$y), c("0", "1", "2"))
        expect_true(all(table(dat$y) > 0), label = smethod)
     }
  }
  expect_warning(small(nreps = 50), "not contain all classes")
  for (Cmat in list(NULL, matrix(rnorm(12), 6))) {
     expect_error(small(6, smethod = "eigende", Cmat = Cmat), 
                  "class had no observations")
  }
})

test_that("rounding error in 'props' does not give missing labels", {
  set.seed(6)
  Cmat <- matrix(rnorm(120), 60)
  third <- 0.333333333
  for (props in list(c(0.7, 0.2, 0.1), c(0.6, 0.3, 0.1), rep(1 / 7, 7), 
                     rep(third, 3), c(third, third, third) + 1e-9)) {
     for (weights in list(NULL, Cmat)) {
        dat <- quiet(simcpfa(arraydim = c(4, 4, 60), nfac = 2, 
                             nclass = length(props), smethod = "eigende", 
                             props = props, corresp = c(0.3, 0.3), 
                             Cmat = weights))
        expect_false(anyNA(dat$y))
        expect_true(all(abs(table(dat$y) - 60 * props) <= 1))
     }
  }
})

test_that("simcpfa() allows a response that depends only on components", {
  set.seed(5)
  dat <- simulate(nfac = 1, corresp = 1, family = "gaussian")
  expect_equal(dat$y, dat$Cmat[, 1])
  dat <- simulate(nfac = 1, corresp = -1, family = "gaussian")
  expect_equal(dat$y, -dat$Cmat[, 1])
  dat <- simulate(smethod = "eigende", corrpred = diag(2), 
                  corresp = rep(1 / sqrt(pi), 2))
  total <- rowSums(dat$Cmat)
  expect_equal(as.numeric(dat$y) - 1, as.numeric(total > median(total)))
  Cmat <- scale(qr.Q(qr(cbind(1, matrix(rnorm(120), 60))))[, -1])
  dat <- simulate(Cmat = Cmat, corresp = rep(sqrt(0.5), 2), 
                  family = "gaussian")
  expect_equal(dat$y, rowSums(Cmat) * sqrt(0.5), tolerance = 1e-6)
})

test_that("simcpfa() draws all weights and errors separately", {
  set.seed(5)
  settings <- expand.grid(model = c("parafac", "parafac2"), modes = 3:4, 
                          reverse = c(FALSE, TRUE), stringsAsFactors = FALSE,
                          technical = c(FALSE, TRUE))
  modenames <- c("distA", "distB", "distC", "distG", "distE")
  tech <- setNames(rep(list(list(dname = "normal")), 5), modenames)
  for (k in 1:nrow(settings)) {
     s <- settings[k, ]
     dims <- 4:6
     if (s$reverse == TRUE) {dims <- 6:4}
     arg <- list(model = s$model, modes = s$modes, 
                 arraydim = c(dims[2:s$modes - 1], 60))
     if (s$model == "parafac2") {arg$pf2num <- rep(4:6, 20)}
     if (s$technical == TRUE) {arg$technical <- tech}
     expect_silent(dat <- do.call(simulate, arg))
     drawn <- unlist(dat[!(names(dat) %in% c("X", "y", "model"))])
     expect_equal(anyDuplicated(drawn), 0)
  }
  for (nvar in c(5, 70)) {
     for (technical in list(list(), tech)) {
        expect_silent(dat <- simulate(arraydim = c(60, nvar), modes = 2, 
                                      model = "pca", technical = technical))
        expect_equal(anyDuplicated(unlist(dat[c("Amat", "Bmat", "Emat")])), 0)
     }
  }
})

test_that("simcpfa() simulates a numeric response", {
  set.seed(6)
  dat <- simulate(arraydim = c(3, 3, 5000), family = "gaussian", 
                  corresp = c(0.6, -0.3))
  expect_true(is.numeric(dat$y))
  expect_equal(as.numeric(cor(dat$Cmat, dat$y)), c(0.6, -0.3), 
               tolerance = 0.1)
  expect_equal(c(mean(dat$y), sd(dat$y)), c(0, 1), tolerance = 0.1)
  expect_error(simulate(family = "gaussian", corresp = c(0.9, -0.9)), 
               "correlations are impossible")
  dat <- simulate(arraydim = c(3, 3, 2), family = "gaussian")
  expect_length(dat$y, 2)
  expect_equal(dim(dat$X), c(3, 3, 2))
  expect_error(simulate(arraydim = c(3, 3, 2)), "more classes than")
})

test_that("simcpfa() uses weights and errors that are provided", {
  set.seed(7)
  Amat <- matrix(rnorm(10), 5); Bmat <- matrix(rnorm(8), 4)
  Cmat <- matrix(rnorm(120), 60); Emat <- array(0, c(5, 4, 60))
  dat <- simulate(Amat = Amat, Bmat = Bmat, Cmat = Cmat, Emat = Emat, 
                  onreps = 1)
  expect_equal(dat$X, outersum(list(Amat, Bmat, Cmat)))
  expect_warning(simulate(Cmat = Cmat), "'onreps' was reduced to 1")
  tech <- list(distA = list(dname = "uniform", min = 3, max = 4))
  dat <- simulate(technical = tech)
  expect_true((all(dat$Amat >= 3)) && (all(dat$Amat <= 4)))
  dat <- simulate(technical = list(distA = list(dname = "uniform")))
  expect_true((all(dat$Amat >= 0)) && (all(dat$Amat <= 1)))
  expect_warning(dat <- simulate(Amat = Amat, technical = tech), 
                 "Provided weights were used")
  expect_equal(dat$Amat, Amat)
})

test_that("simcpfa() uses weights instead of distributions if both exist", {
  set.seed(7)
  given <- list(Amat = matrix(rnorm(10), 5), Bmat = matrix(rnorm(8), 4), 
                Cmat = matrix(rnorm(6), 3), 
                Emat = array(rnorm(3600), c(5, 4, 3, 60)), 
                Gmat = matrix(c(1, 0.5, 0, 1), 2))
  for (name in names(given)) {
     letter <- substr(name, 1, 1)
     arg <- c(given[name], list(arraydim = c(5, 4, 3, 60), modes = 4))
     if (name == "Gmat") {
       arg <- c(arg, list(model = "parafac2", pf2num = rep(4, 60)))
     }
     if (name == "Bmat") {other <- "C"} else {other <- "B"}
     arg$technical <- list(list(dname = "normal"), 
                           list(dname = "uniform", min = 20, max = 21))
     names(arg$technical) <- paste0("dist", c(letter, other))
     expect_warning(dat <- do.call(simulate, arg), 
                    paste0("'", letter, "' had both weights"))
     expect_identical(dat[[name]], given[[name]])
     drawn <- dat[[paste0(other, "mat")]]
     expect_true((all(drawn >= 20)) && (all(drawn <= 21)))
  }
  Amat <- matrix(rnorm(10), 5)
  dat <- simulate(model = "pca", modes = 2, arraydim = c(60, 5), Amat = Amat)
  expect_identical(dat$Amat, Amat)
})

test_that("simcpfa() uses defaults for NULL input (bug 17)", {
  set.seed(8)
  expect_warning(dat <- simulate(nclass = NULL), "'nclass' was set to 2")
  expect_equal(nlevels(dat$y), 2)
  expect_warning(dat <- simulate(nfac = NULL), "'nfac' was set to 2")
  expect_warning(dat <- simulate(modes = NULL), "'modes' was set to 3")
  expect_warning(dat <- simulate(model = NULL), "was set to 'parafac'")
  expect_warning(dat <- simulate(nreps = NULL), "'nreps' was set to 100")
  drawn <- function(...) {
    set.seed(8)
    return(suppressWarnings(simulate(...)))
  }
  expect_identical(drawn(nreps = NULL), drawn(nreps = 100))
  expect_identical(drawn(onreps = NULL), drawn(onreps = 10))
  expect_identical(drawn(corresp = NULL, family = "gaussian"), 
                   drawn(corresp = c(0.5, 0.5), family = "gaussian"))
  used <- formals(simcpfa)[c("nfac", "nclass", "nreps", "onreps", "modes")]
  expect_equal(unlist(used), c(nfac = 2, nclass = 2, nreps = 100, 
                               onreps = 10, modes = 3))
  expect_no_error(simulate(nreps = 1, onreps = 1))
  expect_warning(dat <- simulate(model = "parafac2"), "'pf2num' was set")
  expect_equal(sapply(dat$X, nrow), rep(3:5, 20))
  expect_warning(dat <- simulate(onreps = NULL), "'onreps' was set to 10")
  expect_warning(dat <- simulate(corresp = NULL), "'corresp' was set to")
  expect_warning(dat <- simulate(arraydim = NULL), "'arraydim' was set to")
  expect_equal(dim(dat$X), c(10, 10, 100))
})

test_that("simcpfa() rejects invalid input", {
  bad <- list(list("must be a single character value", family = "poisson"),
              list("'nfac' must be an integer", nfac = 1.5),
              list("'smethod' must be either", smethod = "other"),
              list("'smethod' must be either", smethod = 1),
              list("'smethod' must be either", smethod = list("eigende")),
              list("'smethod' must be either", 
                   smethod = c("logistic", "eigende")),
              list("'props' must contain only finite", props = c(NA, 0.5)),
              list("'props' must contain only finite", props = c(0.5, NaN)),
              list("'nclass' must be an integer", nclass = 1),
              list("must be 2 when 'family'", family = "bin", nclass = 3),
              list("must be 3 or greater", family = "mult", nclass = 2),
              list("numeric vector of length", props = c(0.2, 0.3, 0.5)),
              list("must sum to 1", props = c(0.5, 0.6)),
              list("strictly between 0 and 1", props = c(0, 1)),
              list("strictly between 0 and 1", nclass = 3, 
                   props = c(0, 0.5, 0.5)),
              list("value of 2, 3, or 4", modes = 5),
              list("length equal to 'modes'", arraydim = c(5, 60)),
              list("'arraydim' must be numeric", arraydim = letters[1:3]),
              list("NA or NaN values", arraydim = c(5, NA, 60)),
              list("only finite numbers", arraydim = c(5, Inf, 60)),
              list("integer values of 2", arraydim = c(5, 1, 60)),
              list("integer values of 2", arraydim = c(5, 4.5, 60)),
              list("length equal to 'nfac'", corresp = 0.5),
              list("between -1 and 1", corresp = c(0.5, 1.5)),
              list("between -1 and 1", corresp = c(0.5, -1.5)),
              list("'nreps' must be an integer", nreps = 0),
              list("'onreps' must be an integer", onreps = 1.5),
              list("'meanpred' must have a length", meanpred = 1),
              list("'meanpred' must contain only", meanpred = c(1, Inf)),
              list("not specified correctly", model = "tucker"),
              list("model must be 'pca'", modes = 2, arraydim = c(60, 5)),
              list("modes must be 2", model = "pca"),
              list("'corrpred' must be a matrix", corrpred = 0.5),
              list("square matrix", corrpred = matrix(0.1, 2, 3)),
              list("diagonal values", corrpred = diag(1:2)),
              list("symmetric", corrpred = matrix(c(1, 0.1, 0.5, 1), 2)),
              list("not positive definite", corrpred = matrix(1, 2, 2)),
              list("must be of class 'list'", technical = 3),
              list("can only contain one", technical = list(distZ = list(1))),
              list("can only contain one", 
                   technical = list(distA = list(dname = "normal"), 
                                    distZ = list(1))),
              list("'Amat' must be a matrix", Amat = 1:10),
              list("'Amat'.*number of rows", Amat = matrix(1, 4, 2)),
              list("'Bmat'.*number of columns", Bmat = matrix(1, 4, 3)),
              list("'Cmat'.*non-zero variance", Cmat = matrix(1, 60, 2)),
              list("'Emat'.*dimensions", Emat = array(0, c(5, 4, 59))))
  for (arg in bad) {
     expect_error(do.call(simulate, arg[-1]), arg[[1]], label = arg[[1]])
  }
  parafac2 <- function(...) simulate(model = "parafac2", ...)
  expect_error(parafac2(pf2num = rep(5, 59)), "'pf2num' must have length")
  expect_error(parafac2(pf2num = rep(1, 60)), "values of 2 or greater")
  expect_error(parafac2(pf2num = rep(5, 60), Gmat = matrix(1, 3, 2)), 
               "'Gmat'.*number of rows")
  expect_warning(parafac2(), "'pf2num' was NULL")
  expect_warning(simulate(pf2num = rep(5, 60)), "'pf2num' was ignored")
  expect_warning(simulate(Gmat = diag(2)), "Gmat was provided but was ignored")
  expect_warning(simulate(Dmat = matrix(1, 60, 2)), "'Dmat'.*modes = 3")
  expect_warning(simulate(Dmat = matrix(1, 60, 2), modes = 2, model = "pca", 
                          arraydim = c(60, 5)), "'Dmat'.*modes = 2")
})

test_that("simcpfa() uses classification weights that are provided", {
  set.seed(10)
  weights <- matrix(rnorm(8002), 4001) + 3
  settings <- list(
    list(name = "Bmat", modes = 2, arraydim = c(4001, 3), model = "pca"),
    list(name = "Cmat", modes = 3, arraydim = c(3, 2, 4001)),
    list(name = "Dmat", modes = 4, arraydim = c(2, 2, 2, 4001)))
  for (s in settings) {
     arg <- c(s[-1], setNames(list(weights), s$name))
     sim <- function(...) do.call(simulate, c(arg, list(...)))
     out <- sim(family = "gaussian", corresp = c(0.6, -0.3))
     expect_identical(out[[s$name]], weights)
     expect_equal(as.numeric(cor(weights, out$y)), c(0.6, -0.3), 
                  tolerance = 0.1)
     expect_error(sim(family = "gaussian", corresp = c(0.9, 0.9)), 
                  "correlations are impossible")
     expect_warning(out <- sim(nreps = 100), paste0("'", s$name, "' was prov"))
     y <- as.numeric(out$y) - 1
     expect_equal(as.numeric(cor(weights, y)), c(0.3, 0.3), tolerance = 0.2)
     out <- sim(smethod = "eigende", nclass = 3, props = c(0.2, 0.3, 0.5))
     expect_identical(out[[s$name]], weights)
     expect_equal(levels(out$y), c("0", "1", "2"))
     expect_equal(as.numeric(table(out$y)) / 4001, c(0.2, 0.3, 0.5), 
                  tolerance = 0.01)
     expect_true(all(cor(weights, as.numeric(out$y)) > 0.5))
     arg[[length(arg)]] <- cbind(weights[, 1], 1)
     expect_error(do.call(simulate, arg), "non-zero variance")
  }
  expect_error(simulate(Cmat = cbind(1:60, 1:60), family = "gaussian"), 
               "linearly independent")
})

test_that("simcpfa() works if weights are not related to the response", {
  set.seed(6)
  weights <- matrix(rnorm(120), 60)
  settings <- list(
    list(name = "Bmat", modes = 2, arraydim = c(60, 5), model = "pca"),
    list(name = "Cmat", modes = 3, arraydim = c(5, 4, 60)),
    list(name = "Dmat", modes = 4, arraydim = c(5, 4, 3, 60)))
  for (s in settings) {
     for (nclass in 2:3) {
        arg <- c(s[-1], list(weights, smethod = "eigende", corresp = c(0, 0), 
                             nclass = nclass))
        names(arg)[length(s)] <- s$name
        out <- do.call(simulate, arg)
        expect_identical(out[[s$name]], weights)
        expect_equal(as.numeric(table(out$y)), rep(60 / nclass, nclass))
     }
  }
})

test_that("simcpfa() uses distributions from input 'technical'", {
  set.seed(11)
  modenames <- c(distA = 1, distB = 2, distC = 3, distG = 4, distE = 5)
  tech <- lapply(modenames, function(low) {
            list(dname = "uniform", min = 10 * low, max = 10 * low + 1)})
  inrange <- function(values, low) {
    values <- unlist(values)
    return((all(values >= 10 * low)) && (all(values <= 10 * low + 1)))
  }
  dat <- simulate(technical = tech)
  expect_true((inrange(dat$Amat, 1)) && (inrange(dat$Bmat, 2)))
  expect_true((inrange(dat$Emat, 5)) && (!(inrange(dat$Cmat, 3))))
  dat <- simulate(technical = tech, modes = 4, arraydim = c(5, 4, 3, 60))
  expect_true((inrange(dat$Amat, 1)) && (inrange(dat$Bmat, 2)))
  expect_true((inrange(dat$Cmat, 3)) && (inrange(dat$Emat, 5)))
  dat <- simulate(technical = tech, model = "pca", modes = 2, 
                  arraydim = c(60, 5))
  expect_true((inrange(dat$Amat, 1)) && (inrange(dat$Emat, 5)))
  dat <- simulate(technical = tech, model = "parafac2", pf2num = rep(4, 60))
  expect_true((inrange(dat$Gmat, 4)) && (inrange(dat$Bmat, 2)))
  expect_true(inrange(dat$Emat, 5))
  dat <- simulate(technical = tech, model = "parafac2", pf2num = rep(4, 60),
                  modes = 4, arraydim = c(4, 4, 3, 60))
  expect_true((inrange(dat$Gmat, 4)) && (inrange(dat$Cmat, 3)))
  expect_true(inrange(dat$Emat, 5))
})

test_that("simcpfa() uses Parafac2 weights and errors that are provided", {
  set.seed(12)
  Amat <- lapply(rep(3:5, 20), function(nr) matrix(rnorm(nr * 2), nr))
  errors <- lapply(Amat, function(m) matrix(0, nrow(m), 4))
  dat <- simulate(model = "parafac2", Amat = Amat, Emat = errors)
  expect_identical(dat$Amat, Amat)
  expect_equal(dat$X[[2]], Amat[[2]] %*% (dat$Cmat[2, ] * t(dat$Bmat)))
  errors <- lapply(Amat, function(m) array(0, c(nrow(m), 4, 3)))
  Gmat <- matrix(c(1, 0.5, 0, 1), 2)
  dat <- simulate(model = "parafac2", Emat = errors, modes = 4, Gmat = Gmat,
                  arraydim = c(5, 4, 3, 60), pf2num = sapply(Amat, nrow))
  expect_equal(crossprod(dat$Amat[[3]]), crossprod(Gmat))
  left <- dat$Amat[[3]] %*% diag(dat$Dmat[3, ])
  expect_equal(dat$X[[3]], outersum(list(left, dat$Bmat, dat$Cmat)))
})

test_that("simcpfa() rejects invalid weights and errors", {
  nrows <- rep(3:5, 20)
  Amat <- lapply(nrows, function(nr) matrix(1, nr, 2))
  errors <- lapply(nrows, function(nr) matrix(0, nr, 4))
  arrays <- lapply(nrows, function(nr) array(0, c(nr, 4, 3)))
  change <- function(x, new) {x[[2]] <- new; return(x)}
  text <- matrix("a", 4, 2)
  bad <- list(
    list("must \n\\s+be a list", Amat = matrix(1, 5, 2), pf2num = nrows),
    list("at least two elements", Amat = Amat[1], pf2num = nrows),
    list("length equal to", Amat = Amat[1:9], pf2num = nrows),
    list("list of length 60", Amat = Amat[1:9]),
    list("list of length 60", Amat = matrix(1, 30, 2)),
    list("each element.*must be a matrix", Amat = change(Amat, 1:4)),
    list("not a matrix", Amat = change(Amat, 1:4), pf2num = nrows),
    list("less than two rows", Amat = change(Amat, matrix(1, 1, 2)), 
         pf2num = nrows),
    list("number of rows not equal", Amat = Amat, pf2num = rep(4, 60)),
    list("number of columns", Amat = change(Amat, matrix(1, 4, 3))),
    list("2 of 'Amat' has fewer rows", nfac = 3, corresp = rep(0.2, 3), 
         Amat = lapply(rep(c(3, 2, 4), 20), function(nr) matrix(1, nr, 3))),
    list("2 of 'Amat' is not numeric", Amat = change(Amat, text)),
    list("2 of 'Amat' is not finite", Amat = change(Amat, 0 * Amat[[2]] / 0)),
    list("2 of 'Amat' is not finite", 
         Amat = change(Amat, replace(Amat[[2]], 1, Inf))),
    list("'Emat'.*a list", Emat = 1, pf2num = nrows),
    list("'Emat'.*at least two", Emat = errors[1], pf2num = nrows),
    list("'Emat'.*length equal", Emat = errors[1:9], pf2num = nrows),
    list("2 of 'Emat' is not a matrix", Emat = change(errors, 1), 
         pf2num = nrows),
    list("2 of 'Emat' has number of rows", pf2num = nrows, 
         Emat = change(errors, errors[[1]])),
    list("2 of 'Emat' must have number of col", pf2num = nrows, 
         Emat = change(errors, errors[[2]][, 1:2])),
    list("2 of 'Emat' is not finite", pf2num = nrows, 
         Emat = change(errors, errors[[2]] / 0)),
    list("2 of 'Emat' is not finite", pf2num = nrows, 
         Emat = change(errors, replace(errors[[2]], 1, Inf))),
    list("must be numeric", pf2num = rep("4", 60)),
    list("NA or NaN", pf2num = c(NA, rep(4, 59))),
    list("finite values", pf2num = c(Inf, rep(4, 59))),
    list("2 of 'Emat' is not numeric", pf2num = nrows, 
         Emat = change(errors, matrix("a", 4, 4))),
    list("'Gmat'.*must be numeric", Gmat = matrix("a", 2, 2), 
         pf2num = nrows),
    list("integer values of 2", pf2num = rep(4.5, 60)),
    list("integer values of 2", pf2num = c(4.5, rep(4, 59))),
    list("values of 2 or greater", pf2num = c(1, rep(4, 59))),
    list("than or equal to 'nfac'", pf2num = c(2, rep(4, 59)), nfac = 3, 
         corresp = rep(0.2, 3)),
    list("greater \n\\s+than or equal to 'nfac'", pf2num = rep(2, 60), 
         nfac = 3, corresp = rep(0.2, 3)),
    list("'Gmat' must be a matrix", Gmat = 1, pf2num = nrows),
    list("'Gmat'.*number of columns", Gmat = matrix(1, 2, 3), 
         pf2num = nrows),
    list("only finite", Gmat = matrix(Inf, 2, 2), pf2num = nrows),
    list("only finite", Gmat = matrix(c(Inf, 1, 1, 1), 2), pf2num = nrows))
  for (arg in bad) {
     expect_error(do.call(simulate, c(arg[-1], list(model = "parafac2"))), 
                  arg[[1]], label = arg[[1]])
  }
  bad <- list(
    list("not an array", change(arrays, 1)),
    list("three-way array", change(arrays, matrix(0, 4, 4))),
    list("first dimension", change(arrays, arrays[[1]])),
    list("second dimension", change(arrays, arrays[[2]][, 1:3, ])),
    list("third dimension", change(arrays, arrays[[2]][, , 1:2])),
    list("array dimension of", change(arrays, array(0, c(1, 4, 3)))),
    list("not numeric", change(arrays, array("a", c(4, 4, 3)))),
    list("not finite", change(arrays, arrays[[2]] / 0)),
    list("not finite", change(arrays, replace(arrays[[2]], 1, Inf))))
  for (arg in bad) {
     expect_error(simulate(model = "parafac2", modes = 4, pf2num = nrows, 
                           arraydim = c(5, 4, 3, 60), Emat = arg[[2]]), 
                  arg[[1]], label = arg[[1]])
  }
  fourway <- function(...) {
    simulate(modes = 4, arraydim = c(5, 4, 3, 60), ...)
  }
  expect_error(fourway(Dmat = matrix(1, 60, 2)), "non-zero variance")
  expect_error(fourway(Dmat = matrix(1, 59, 2)), "'Dmat'.*number of rows")
  expect_error(fourway(Dmat = matrix(1, 60, 3)), "'Dmat'.*number of columns")
  expect_error(fourway(Dmat = 1:60), "'Dmat'.*must be a matrix")
  expect_error(fourway(Dmat = matrix("a", 60, 2)), "'Dmat'.*numeric")
  expect_error(fourway(Dmat = matrix(Inf, 60, 2)), "'Dmat'.*finite")
  expect_error(fourway(Dmat = matrix(c(Inf, 1:119), 60)), "'Dmat'.*finite")
  expect_error(fourway(Cmat = matrix(1, 4, 2)), "'Cmat'.*number of rows")
  expect_error(fourway(Cmat = matrix(NaN, 3, 2)), "only finite numbers")
  expect_error(simulate(Bmat = matrix("a", 4, 2)), "only real numbers")
  expect_error(simulate(Emat = 1:5), "3-way or 4-way array")
  expect_error(simulate(technical = list(1)), "valid named")
  expect_error(simulate(technical = list(distA = 1)), "not of class 'list'")
  expect_error(simulate(technical = list(distA = list(mean = 1))), 
               "must be named 'dname'")
  expect_warning(simulate(Dmat = matrix(1, 60, 2)), "'Dmat' was provided")
  flat <- function(...) {
    simulate(model = "pca", modes = 2, arraydim = c(60, 5), ...)
  }
  expect_warning(flat(Cmat = matrix(1, 60, 2)), "'Cmat' was provided")
  expect_error(flat(Bmat = matrix(1, 60, 2)), "non-zero variance")
  expect_error(flat(Emat = matrix(1, 5, 60)), "dimensions equal")
  expect_error(flat(Emat = matrix(1, 60, 4)), "dimensions equal")
  expect_error(flat(Emat = 1:5), "must be a matrix")
  expect_error(flat(Emat = matrix("a", 60, 5)), "must be numeric")
  expect_warning(dat <- flat(arraydim = NULL), "'arraydim' was set to")
  expect_equal(dim(dat$X), c(10, 100))
  expect_warning(dat <- fourway(arraydim = NULL), "'arraydim' was set to")
  expect_equal(dim(dat$X), c(10, 10, 10, 100))
  bad <- list(
    list("'corresp' must not contain", corresp = c(NA, 0.5)),
    list("'meanpred' must not contain", meanpred = c(NA, 0.5)),
    list("single character value", model = 1),
    list("'corrpred' must not contain", corrpred = matrix(NA_real_, 2, 2)),
    list("'corrpred' must not contain", corrpred = matrix(c(1, NA, 0, 1), 2)),
    list("square matrix", corrpred = diag(3)),
    list("diagonal values of 1", corrpred = diag(2) / 2),
    list("between \n\\s+-1 and 1", corrpred = matrix(c(1, 2, 2, 1), 2)),
    list("only contain valid lists", technical = 
           list(distA = list(dname = "normal"), distA = list(dname = "x"))),
    list("names that are of class", technical = list(distA = list(1))),
    list("'Amat'.*number of columns", Amat = matrix(1, 5, 3)),
    list("'Amat'.*must be numeric", Amat = matrix("a", 5, 2)),
    list("'Bmat'.*must be a matrix", Bmat = 1:4),
    list("'Bmat'.*number of rows", Bmat = matrix(1, 5, 2)),
    list("'Bmat'.*finite", Bmat = matrix(NaN, 4, 2)),
    list("'Bmat'.*finite", Bmat = matrix(c(Inf, 1:7), 4)),
    list("'Cmat'.*finite", Cmat = matrix(c(Inf, 1:119), 60)),
    list("'Cmat'.*must be a matrix", Cmat = 1:60),
    list("'Cmat'.*number of columns", Cmat = matrix(1, 60, 3)),
    list("'Cmat'.*must be numeric", Cmat = matrix("a", 60, 2)),
    list("'Emat'.*must be numeric", Emat = array("a", c(5, 4, 60))),
    list("more classes than", nclass = 60),
    list("impossible", smethod = "eigende", corresp = c(0.9, -0.9)))
  for (arg in bad) {
     expect_error(do.call(simulate, arg[-1]), arg[[1]], label = arg[[1]])
  }
})

test_that("simcpfa() rejects weights and errors that are not finite", {
  good <- list(parafac = list(Amat = matrix(1, 5, 2), 
                              Emat = array(0, c(5, 4, 60))), 
               pca = list(Amat = matrix(1, 7, 2), Emat = matrix(0, 60, 7)))
  shape <- list(pca = list(model = "pca", modes = 2, arraydim = c(60, 7)))
  for (model in names(good)) {
     for (name in c("Amat", "Emat")) {
        arg <- c(shape[[model]], good[[model]][name])
        dat <- do.call(simulate, arg)
        expect_equal(dat[[name]], arg[[name]])
        for (value in c(NA, NaN, Inf, -Inf)) {
           arg[[name]] <- replace(good[[model]][[name]], 3, value)
           expect_error(do.call(simulate, arg), 
                        paste0("'", name, "'.*only finite"), 
                        label = paste(model, name, value))
        }
     }
  }
  Cmat <- matrix(c(1.7e308, -1.7e308), 60, 2)
  for (nclass in 2:3) {
     set.seed(1)
     said <- capture_warnings(
               expect_error(simulate(Cmat = Cmat, nclass = nclass, nreps = 50), 
                            "Failed to simulate class labels"))
     expect_match(said, "were ignored", all = FALSE)
     expect_false(any(grepl("NAs produced", said)))
  }
})

test_that("distdraw() draws from each distribution", {
  draws <- list(
    normal = list(list(mean = 2, sd = 3), rnorm),
    uniform = list(list(min = 1, max = 4), runif),
    gamma = list(list(shape = 2, scale = 3), rgamma),
    beta = list(list(shape1 = 2, shape2 = 3), rbeta),
    binomial = list(list(size = 5, prob = 0.3), rbinom),
    poisson = list(list(lambda = 4), rpois),
    exponential = list(list(rate = 2), rexp),
    geometric = list(list(prob = 0.2), rgeom),
    negbinomial = list(list(size = 3, prob = 0.4), rnbinom),
    hypergeo = list(list(m = 6, n = 5, k = 4), rhyper),
    lognormal = list(list(meanlog = 1, sdlog = 0.5), rlnorm),
    cauchy = list(list(location = 1, scale = 2), rcauchy))
  for (dname in names(draws)) {
     params <- draws[[dname]][[1]]
     set.seed(9)
     expected <- do.call(draws[[dname]][[2]], c(list(20), params))
     set.seed(9)
     expect_identical(distdraw(dname, n = 20, params = params), expected)
     expect_length(distdraw(dname, n = 3), 3)
  }
  set.seed(9)
  expected <- rnorm(5, mean = 0, sd = 2)
  set.seed(9)
  expect_identical(distdraw("Normal", 5, params = list(SD = 2)), expected)
})

test_that("distdraw() uses standard values for missing parameters", {
  standard <- list(
    normal = list(rnorm, mean = 0, sd = 1), 
    uniform = list(runif, min = 0, max = 1), 
    gamma = list(rgamma, shape = 1, scale = 1), 
    beta = list(rbeta, shape1 = 1, shape2 = 1), 
    binomial = list(rbinom, size = 1, prob = 0.5), 
    poisson = list(rpois, lambda = 1), 
    exponential = list(rexp, rate = 1), 
    geometric = list(rgeom, prob = 0.5), 
    negbinomial = list(rnbinom, size = 1, prob = 0.5), 
    hypergeo = list(rhyper, m = 1, n = 1, k = 1), 
    lognormal = list(rlnorm, meanlog = 0, sdlog = 1), 
    cauchy = list(rcauchy, location = 0, scale = 1))
  for (dname in names(standard)) {
     arg <- c(list(20), standard[[dname]][-1])
     set.seed(9)
     expected <- do.call(standard[[dname]][[1]], arg)
     set.seed(9)
     expect_identical(distdraw(dname, 20), expected, label = dname)
     set.seed(9)
     expect_identical(distdraw(dname, 20, list()), expected, label = dname)
  }
})

test_that("distdraw() allows values at the limits of a parameter", {
  expect_identical(distdraw("binomial", 5, list(size = 0)), integer(5))
  expect_identical(distdraw("binomial", 5, list(prob = 0)), integer(5))
  expect_identical(distdraw("binomial", 5, list(prob = 1)), rep(1L, 5))
  expect_identical(distdraw("poisson", 5, list(lambda = 0)), integer(5))
  expect_identical(distdraw("geometric", 5, list(prob = 1)), integer(5))
  expect_identical(distdraw("negbinomial", 5, list(prob = 1)), integer(5))
  expect_identical(distdraw("hypergeo", 5, list(m = 0)), integer(5))
  expect_identical(distdraw("hypergeo", 5, list(n = 0)), rep(1L, 5))
  expect_identical(distdraw("hypergeo", 5, list(k = 0)), integer(5))
  expect_identical(distdraw("hypergeo", 5, list(k = 2)), rep(1L, 5))
})

test_that("distdraw() accepts whole numbers with rounding error (bug 41)", {
  whole <- 3
  almost <- 0.1 * 3 * 10
  expect_false(whole == almost)
  settings <- list(list("binomial", "size"), list("negbinomial", "size"), 
                   list("hypergeo", c("m", "n")), 
                   list("hypergeo", c("m", "n", "k")))
  for (s in settings) {
     draws <- lapply(c(whole, almost), function(value) {
                params <- as.list(rep(value, length(s[[2]])))
                names(params) <- s[[2]]
                set.seed(3)
                return(distdraw(s[[1]], 20, params))})
     expect_identical(draws[[2]], draws[[1]], label = s[[1]])
     expect_false(anyNA(draws[[2]]), label = s[[1]])
  }
  almost <- 1 - 1e-10
  expect_identical(distdraw("hypergeo", 5, list(m = almost, n = almost, 
                                                k = 2)), rep(1L, 5))
  used <- NULL
  local_mocked_bindings(rnbinom = function(n, size, prob) {
    used <<- size
    return(stats::rnbinom(n, size, prob))}, .package = "cpfa")
  distdraw("negbinomial", 5, list(size = almost))
  expect_identical(used, 1)
})

test_that("distdraw() rejects invalid input", {
  expect_error(distdraw(n = 1:2), "single value")
  expect_error(distdraw(n = Inf), "finite number")
  expect_error(distdraw(n = NA_real_), "finite number")
  expect_error(distdraw(n = 1.5), "integer value")
  expect_error(distdraw(n = "5"), "integer value")
  expect_error(distdraw(modes = "Z"), "one of the following")
  expect_error(distdraw(modes = c("A", "B")), "single letter")
  expect_error(distdraw("weibull", modes = "B"), "mode 'B'.*valid distr")
  expect_error(distdraw(params = list(mean = "a")), "numeric")
  for (value in list(TRUE, "1", NA)) {
     expect_error(distdraw(params = list(mean = 0, sd = value)), "numeric")
  }
  expect_error(distdraw(params = list(1)), "named list")
  expect_error(distdraw(params = c(mean = 1)), "must be a named list")
  expect_error(distdraw(c("normal", "gamma")), "valid distr")
  expect_error(distdraw(params = list(mean = NULL)), "numeric")
  for (value in list(1:2, numeric(0), NA_real_, NaN, Inf)) {
     expect_error(distdraw(params = list(mean = value)), "single finite")
  }
  expect_error(distdraw(params = list(mean = 1, Mean = 2)), "duplicate")
  expect_error(distdraw(params = list(mean = 1, rate = 1)), 
               "invalid parameter name.*rate")
  bad <- list(normal = list(sd = 0), uniform = list(min = 1, max = 1),
              gamma = list(shape = 0), gamma = list(scale = 0),
              beta = list(shape1 = 0), beta = list(shape2 = 0),
              binomial = list(size = -1), binomial = list(size = 1.5),
              binomial = list(prob = 1.1), binomial = list(prob = -0.1), 
              poisson = list(lambda = -1), exponential = list(rate = 0), 
              geometric = list(prob = 0), geometric = list(prob = 1.1), 
              negbinomial = list(size = 0), negbinomial = list(size = 1.5),
              negbinomial = list(prob = 0), negbinomial = list(prob = 1.1), 
              hypergeo = list(m = -1),
              hypergeo = list(n = -1), hypergeo = list(k = -1),
              hypergeo = list(m = 6.5), hypergeo = list(n = 1.5), 
              hypergeo = list(k = 1.5), hypergeo = list(k = 99),
              lognormal = list(sdlog = 0), cauchy = list(scale = 0))
  for (i in seq_along(bad)) {
     expect_error(distdraw(names(bad)[i], params = bad[[i]]), "must|cannot", 
                  label = paste(names(bad)[i], names(bad[[i]])))
  }
})