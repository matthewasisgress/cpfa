project <- 
  function(x, weights) 
{
    design <- sapply(1:ncol(weights[[1]]), function(r) {
                as.vector(Reduce(outer, lapply(weights, function(m) m[, r])))})
    slabs <- matrix(x, nrow = nrow(design))
    return(t(solve(crossprod(design), crossprod(design, slabs))))
}

test_that("weights for new data are least squares projections (Parafac)", {
  for (modes in 3:4) {
     fit <- tuned(modes = modes)
     object <- fit$object
     expect_silent(out <- predict(object, newdata = fit$newx, 
                                  type = "classify.weights"))
     expect_named(out, c("1-component(s)", "2-component(s)"))
     for (w in 1:2) {
        weights <- list(object$Aweights[[w]], object$Bweights[[w]])
        if (modes == 4) {weights <- c(weights, object$Cweights[w])}
        hand <- scale(project(fit$newx, weights), object$scenters[[w]], 
                      object$sscales[[w]])
        expect_equal(out[[w]], hand, ignore_attr = TRUE)
     }
  }
})

test_that("weights for new data are projections on loadings (PCA)", {
  fit <- tuned("binomial", "pca")
  object <- fit$object
  out <- predict(object, newdata = fit$newx, type = "classify.weights")
  scores <- scale(fit$newx, colMeans(fit$x), FALSE) %*% object$Aweights[[2]]
  hand <- scale(scores, object$scenters[[2]], object$sscales[[2]])
  expect_equal(out[[2]], hand, ignore_attr = TRUE)
})

test_that("weights for the training data match the weights in the object", {
  for (model in c("parafac", "parafac2", "pca")) {
     object <- tuned("binomial", model)$object
     set.seed(1)
     out <- predict(object, type = "classify.weights")
     for (w in 1:2) {
        expect_equal(out[[w]], object$train.weights[[w]], 
                     ignore_attr = TRUE, tolerance = 0.03)
     }
  }
})

test_that("observations are predicted one by one for any constraint", {
  dat <- makedata()
  dat$x <- dat$x + 5 * outersum(list(matrix(1, 6), matrix(1, 5), 
                                     matrix(1, 60)))
  for (last in c("uncons", "nonneg", "orthog", "smonon", "smooth")) {
     object <- tfit(dat$x[, , 1:45], dat$y[1:45], 
                    const = c("uncons", "uncons", last), nstart = 3, 
                    ctol = 1e-3, maxit = 50)
     all <- predict(object, dat$x[, , 46:60], type = "classify.weights")[[1]]
     one <- predict(object, dat$x[, , 50, drop = FALSE], 
                    type = "classify.weights")[[1]]
     expect_equal(one[1, ], all[5, ], label = last)
     raw <- sweep(sweep(all, 2, object$sscales[[1]], "*"), 2, 
                  object$scenters[[1]], "+")
     if (nonnegcheck(last)) {
       expect_true(all(raw > -1e-8), label = last)
     } else {
       weights <- list(object$Aweights[[1]], object$Bweights[[1]])
       expect_equal(raw, project(dat$x[, , 46:60], weights), label = last, 
                    ignore_attr = TRUE)
     }
  }
})

test_that("new weights keep their scale when weights are orthogonal", {
  dat <- makedata()
  object <- tfit(dat$x[, , 1:45], dat$y[1:45], 
                 const = c("uncons", "uncons", "orthog"))
  out <- predict(object, type = "classify.weights")[[1]]
  expect_equal(out, object$train.weights[[1]], ignore_attr = TRUE, 
               tolerance = 0.1)
  out <- predict(object, dat$x[, , 46:60], type = "classify.weights")[[1]]
  expect_gt(min(apply(out, 2, sd)), 0.5)
})

test_that("labels follow from probabilities", {
  for (family in c("binomial", "multinomial")) {
     for (model in c("parafac", "parafac2", "pca")) {
        if ((family == "multinomial") && (model != "parafac")) {next}
        fit <- tuned(family, model)
        set.seed(1)
        label <- predict(fit$object, newdata = fit$newx, type = "response")
        set.seed(1)
        prob <- predict(fit$object, newdata = fit$newx, type = "prob")
        names2 <- paste0("fac.", rep(1:2, each = 6), tolower(allmethods))
        expect_named(label, names2)
        expect_named(prob, names2)
        for (j in names2) {
           if (family == "binomial") {
             expect_equal(label[[j]], as.numeric(prob[[j]] > 0.5), label = j)
           } else {
             expect_equal(dim(prob[[j]]), c(15, 3))
             expect_equal(rowSums(prob[[j]]), rep(1, 15), label = j, 
                          ignore_attr = TRUE, tolerance = 1e-6)
             expect_equal(label[[j]], apply(prob[[j]], 1, which.max) - 1, 
                          label = j, ignore_attr = TRUE)
           }
        }
     }
  }
})

test_that("extreme observations have probabilities and labels (bug 82)", {
  for (family in c("binomial", "multinomial")) {
     fit <- tuned(family, "pca")
     object <- fit$object
     newx <- rbind(1e5 * fit$newx[1:3, ], -1e5 * fit$newx[1:3, ])
     weights <- predict(object, newdata = newx, type = "classify.weights")
     label <- predict(object, newdata = newx, type = "response")
     prob <- predict(object, newdata = newx, type = "prob")
     frac <- object$priorweights$frac
     out <- probhelper(object$method, 1:2, family, nlevels(fit$y), 
                       object$opt.model, object$opt.param, weights, 
                       object$train.weights, fit$y, frac = frac)
     for (w in 1:2) {
        x <- as.matrix(weights[[w]])
        model <- object$opt.model[[w]]
        train <- object$train.weights[[w]]
        pred <- imphelper(w, as.character(1:6), object$opt.model, x, 1:2, 0.5, 
                          6, family, fit$y, fit$y, NULL, object$opt.param, 
                          train, frac = frac)
        for (k in 1:6) {
           name <- names(prob)[6 * (w - 1) + k]
           p <- as.matrix(prob[[name]])
           expect_equal(out[[name]], p, label = name, ignore_attr = TRUE)
           if (family == "binomial") {p <- cbind(1 - p, p)}
           expect_true(all(is.finite(p)), label = name)
           expect_equal(rowSums(p), rep(1, 6), label = name, 
                        ignore_attr = TRUE, tolerance = 1e-6)
           expect_equal(label[[name]], apply(p, 1, which.max) - 1, 
                        label = name, ignore_attr = TRUE)
           expect_equal(pred[, k], label[[name]], label = name)
        }
        beta <- coef(model[[1]], s = "lambda.min")
        if (family == "binomial") {beta <- list(0 * beta, beta)}
        beta <- do.call(cbind, lapply(beta, as.matrix))
        score <- cbind(1, x, if (w == 1) {0}) %*% beta
        hand <- rda::rda(t(train), as.numeric(fit$y) - 1, xnew = t(x), 
                         prior = model[[5]]$prior, alpha = model[[5]]$alpha, 
                         delta = model[[5]]$delta)
        expect_equal(pred[, 1], apply(score, 1, which.max) - 1, 
                     ignore_attr = TRUE)
        expect_equal(pred[, 5], drop(hand$yhat.new) - 1, ignore_attr = TRUE)
     }
  }
})

test_that("RDA can predict classes that are far apart (bug 82)", {
  for (k in 2:3) {
     set.seed(1)
     y <- factor(rep(1:k - 1, length.out = 60))
     x <- cbind(1000 * as.numeric(y), 0) + rnorm(120)
     param <- list(rda.alpha = c(0.9999, 0.999)[k - 1], delta = 0)
     fit <- quiet(tunecpfa(x, y, model = "pca", nfac = 1, nfolds = 3, 
                           method = "RDA", parameters = param, 
                           family = c("binomial", "multinomial")[k - 1], 
                           verbose = FALSE))
     newx <- cbind(c(1000 * 1:k, 1600), 0)
     class <- c(1:k, 2)
     label <- predict(fit, newdata = newx, type = "response")[[1]]
     expect_equal(label, class - 1)
     prob <- predict(fit, newdata = newx, type = "prob")[[1]]
     hand <- diag(k)[class, ]
     if (k == 2) {hand <- hand[, 2]}
     expect_equal(prob, hand, ignore_attr = TRUE)
  }
})

test_that("labels are accurate for new observations", {
  fit <- tuned("multinomial")
  label <- predict(fit$object, newdata = fit$newx, type = "response")
  accuracy <- colMeans(label == as.numeric(fit$newy) - 1)
  expect_true(all(accuracy[grepl("fac.2", names(accuracy))] > 0.5))
  fit <- tuned("gaussian")
  pred <- predict(fit$object, newdata = fit$newx, type = "response")
  expect_true(all(cor(pred[, grepl("fac.2", names(pred))], fit$newy) > 0.8))
})

test_that("predictions match direct calls to other packages", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     fit <- tuned(family)
     object <- fit$object
     if (family == "gaussian") {type <- "response"} else {type <- "prob"}
     pred <- predict(object, newdata = fit$newx, type = type)
     weights <- predict(object, newdata = fit$newx, type = "classify.weights")
     for (name in names(pred)) {
        w <- as.numeric(substr(name, 5, 5))
        method <- which(tolower(allmethods) == substring(name, 6))
        hand <- direct(object$opt.model[[w]][[method]], object$opt.param[w, ], 
                       as.matrix(weights[[w]]), object$train.weights[[w]], 
                       fit$y)
        if (family == "binomial") {hand <- hand[, ncol(hand)]}
        if (family == "gaussian") {hand <- hand * sd(fit$y) + mean(fit$y)}
        expect_equal(pred[[name]], hand, ignore_attr = TRUE, 
                     label = paste(family, name))
     }
  }
})

test_that("GBM probabilities can be in a vector or in a matrix (bug 26)", {
  fit <- tuned("multinomial")
  object <- replicated("multinomial")
  call <- function(type) {
    predict(fit$object, newdata = fit$newx, type = type, method = "GBM")
  }
  results <- function() {
    set.seed(1)
    importance <- pficpfa(object, nshuffles = 2)
    return(list(call("prob"), call("response"), 
                importance[importance$method == "GBM", ], 
                enscpfa(fit$object, newdata = fit$newx, 
                        method = ensmethods)$prob))
  }
  hand <- results()
  expect_gt(nrow(hand[[3]]), 0)
  local_mocked_bindings(predict = vectorform, .package = "cpfa")
  expect_equal(results(), hand)
})

test_that("SVM probabilities are in the order of the classes (bug 4)", {
  dat <- makedata("pca", nclass = 3)
  ids <- order(match(dat$y, c("2", "0", "1")))
  object <- tfit(dat$x[ids, ], dat$y[ids], "pca", method = "SVM", 
                 family = "multinomial")
  prob <- predict(object, type = "prob")[[1]]
  label <- predict(object, type = "response")[[1]]
  expect_equal(unname(apply(prob, 1, which.max)) - 1, label)
  expect_gt(mean(label == as.numeric(dat$y[ids]) - 1), 0.7)
})

test_that("svmhelper() finds the weight of each class by its name", {
  dat <- features(3)
  frac <- c("0" = 0.5, "1" = 5, "2" = 3)
  ids <- which(dat$y != "1")
  fit <- e1071::svm(dat$x[rev(ids), ], dat$y[rev(ids)], probability = TRUE)
  hand <- attr(predict(fit, dat$x, probability = TRUE), "probabilities")
  out <- svmhelper(fit, dat$x)
  expect_equal(out, hand[, c("0", "2")])
  out <- svmhelper(fit, dat$x, frac = frac)
  expect_equal(colnames(out), c("0", "2"))
  expect_equal(rowSums(out), rep(1, 60), ignore_attr = TRUE)
  expect_equal(out[, "2"] / out[, "0"], 6 * hand[, "2"] / hand[, "0"])
  expect_equal(svmhelper(fit, dat$x[1, , drop = FALSE], frac = frac), 
               out[1, , drop = FALSE])
  y <- factor(rep(10:0, 6), levels = 0:10)
  fit <- e1071::svm(cbind(as.numeric(y), rnorm(66)), y, probability = TRUE)
  expect_equal(colnames(svmhelper(fit, matrix(1:4, 2))), as.character(0:10))
})

test_that("SVM probabilities are weighted by the inverse of 'prior'", {
  dat <- makedata("pca", nclass = 3)
  for (prior in list(c(0.7, 0.3), c(0.2, 0.1, 0.7))) {
     y <- dat$y
     if (length(prior) == 2) {y <- factor((dat$y == 1) + 0)}
     object <- tfit(dat$x, y, "pca", method = "SVM", prior = prior, 
                    family = c("binomial", "multinomial")[length(prior) - 1])
     fit <- object$opt.model[[1]][[2]]
     x <- object$train.weights[[1]]
     hand <- attr(predict(fit, x, probability = TRUE), "probabilities")
     prob <- predict(object, type = "prob")[[1]]
     if (length(prior) == 2) {prob <- cbind(1 - prob, prob)}
     expect_equal(rowSums(prob), rep(1, 60), ignore_attr = TRUE)
     for (k in 2:length(prior)) {
        odds <- hand[, as.character(k - 1)] / hand[, "0"]
        expect_equal(prob[, k] / prob[, 1], odds * prior[1] / prior[k], 
                     ignore_attr = TRUE)
     }
     label <- predict(object, type = "response")[[1]]
     expect_equal(label, max.col(prob) - 1)
     expect_true(any(label != max.col(hand[, order(colnames(hand))]) - 1))
  }
})

test_that("argument 'threshold' sets the cutoff for two classes", {
  fit <- tuned()
  object <- fit$object
  prob <- predict(object, newdata = fit$newx, type = "prob")
  label <- predict(object, newdata = fit$newx, type = "response", 
                   threshold = 0.7)
  expect_equal(label$fac.2svm, as.numeric(prob$fac.2svm > 0.7))
  for (k in seq_along(prob)) {
     cutoff <- prob[[k]][5]
     label <- predict(object, newdata = fit$newx, type = "response", 
                      threshold = cutoff)
     expect_equal(label[[k]], as.numeric(prob[[k]] > cutoff), 
                  label = names(prob)[k])
  }
  label <- predict(object, type = "response", threshold = 1)
  expect_true(all(label == 0))
  label <- predict(object, type = "response", threshold = 0)
  expect_equal(label$fac.2svm, rep(1, 45))
  for (threshold in list(-0.1, 1.1, c(0.2, 0.5), "a", "0.5", NA)) {
     expect_error(predict(object, type = "response", threshold = threshold),
                  "single real number from 0 to 1")
  }
  expect_warning(predict(tuned("multinomial")$object, type = "response", 
                         threshold = 0.5), "not currently implemented")
  expect_warning(predict(tuned("gaussian")$object, type = "response", 
                         threshold = 0.5), "is ignored")
})

test_that("argument 'method' selects methods", {
  fit <- tuned()
  all <- predict(fit$object, newdata = fit$newx, type = "response")
  some <- predict(fit$object, newdata = fit$newx, type = "response", 
                  method = c("rf", "PLR"))
  expect_named(some, c("fac.1plr", "fac.1rf", "fac.2plr", "fac.2rf"))
  expect_equal(some, all[, names(some)])
  expect_error(predict(fit$object, type = "response", method = "LDA"), 
               "is not valid")
  expect_error(predict(tuned("gaussian")$object, type = "response", 
                       method = "RDA"), "was not tuned")
})

test_that("new data can have the classification mode in any position", {
  dat <- makedata()
  foldid <- rep(1:3, 15)
  one <- tfit(dat$x[, , 1:45], dat$y[1:45], foldid = foldid)
  hand <- predict(one, dat$x[, , 46:60], type = "response")
  x <- aperm(dat$x, c(1, 3, 2))
  two <- tfit(x[, 1:45, ], dat$y[1:45], cmode = 2, foldid = foldid)
  expect_equal(predict(two, x[, 46:60, ], type = "response"), hand)
  hand <- predict(one, dat$x[, , 1:45], type = "classify.weights")
  expect_equal(predict(one, type = "classify.weights"), hand)
  expect_equal(predict(two, type = "classify.weights"), hand)
})

test_that("new data are transposed for PCA with 'cmode = 2' (bug 5)", {
  dat <- makedata("pca")
  one <- tfit(dat$x[1:45, ], dat$y[1:45], "pca")
  hand <- predict(one, dat$x[46:60, ], type = "classify.weights")
  two <- tfit(t(dat$x[1:45, ]), dat$y[1:45], "pca", cmode = 2)
  out <- predict(two, t(dat$x[46:60, ]), type = "classify.weights")
  expect_equal(out, hand)
  hand <- predict(one, dat$x[1:45, ], type = "classify.weights")
  expect_equal(predict(one, type = "classify.weights"), hand)
  expect_equal(predict(two, type = "classify.weights"), hand)
})

test_that("one new observation can be predicted (bug 12)", {
  for (model in c("parafac", "parafac2", "pca")) {
     fit <- tuned("binomial", model)
     set.seed(1)
     all <- predict(fit$object, newdata = fit$newx, type = "prob")
     set.seed(1)
     one <- predict(fit$object, newdata = subobs(fit$newx, 1), type = "prob")
     expect_equal(unlist(one), sapply(all, `[`, 1), tolerance = 0.01)
  }
  fit <- tuned("multinomial")
  one <- predict(fit$object, newdata = subobs(fit$newx, 1), type = "prob")
  expect_equal(sapply(one, dim), matrix(c(1, 3), 2, 12), ignore_attr = TRUE)
  for (family in c("binomial", "multinomial", "gaussian")) {
     fit <- tuned(family)
     all <- predict(fit$object, newdata = fit$newx, type = "response")
     for (i in 1:3) {
        one <- predict(fit$object, newdata = subobs(fit$newx, i), 
                       type = "response")
        expect_equal(one, all[i, ], ignore_attr = TRUE)
     }
  }
})

project2 <- 
  function(x, factors, B) 
{
    best <- Inf
    product <- crossprod(factors) * crossprod(B)
    starts <- rbind(1, diag(ncol(B)))
    for (k in 1:nrow(starts)) {
       weights <- starts[k, ]
       for (iter in 1:500) {
          old <- weights
          s <- svd(x %*% B %*% (weights * t(factors)))
          right <- colSums(factors * (s$v %*% crossprod(s$u, x) %*% B))
          weights <- as.numeric(multiway::fnnls(product, right))
          if (max(abs(weights - old)) < 1e-9) {break}
       }
       loss <- sum(weights * (product %*% weights)) - 2 * sum(weights * right)
       if (loss < best) {
         best <- loss
         out <- weights
       }
    }
    return(out)
}

shrink <- 
  function(x, ids, by) 
{
    if (is.list(x)) {
      x[ids] <- lapply(x[ids], function(m) by * m)
    } else if (length(dim(x)) == 3) {
      x[, , ids] <- by * x[, , ids]
    } else {
      x[, , , ids] <- by * x[, , , ids]
    }
    return(x)
}

test_that("new data can contain only zeros (bug 97)", {
  for (model in c("parafac", "parafac2")) {
     for (modes in 3:4) {
        fit <- tuned("binomial", model, modes)
        object <- fit$object
        for (by in c(0, 1e-14)) {
           newx <- shrink(fit$newx, 1:2, by)
           one <- predict(object, subobs(newx, 1:2), type = "classify.weights")
           all <- predict(object, newx, type = "classify.weights")
           for (w in 1:2) {
              hand <- scale(matrix(0, 2, w), object$scenters[[w]], 
                            object$sscales[[w]])
              expect_equal(one[[w]], hand, ignore_attr = TRUE, 
                           label = paste(model, modes, by))
              expect_equal(all[[w]][1:2, , drop = FALSE], hand, 
                           ignore_attr = TRUE)
           }
        }
     }
  }
  dat <- makedata()
  x <- aperm(shrink(dat$x, 46:47, 0), c(3, 1, 2))
  object <- tfit(x[1:45, , ], dat$y[1:45], cmode = 1)
  one <- predict(object, x[46:47, , ], type = "classify.weights")[[1]]
  all <- predict(object, x[46:60, , ], type = "classify.weights")[[1]]
  expect_equal(one, all[1:2, , drop = FALSE], ignore_attr = TRUE)
  for (family in c("binomial", "multinomial", "gaussian")) {
     fit <- tuned(family)
     newx <- shrink(fit$newx, 1:2, 0)
     one <- predict(fit$object, newx[, , 1:2], type = "response")
     all <- predict(fit$object, newx, type = "response")
     expect_equal(one, all[1:2, ], ignore_attr = TRUE)
     expect_true(all(is.finite(as.matrix(one))))
  }
  both <- enscpfa(fit$object, newdata = newx[, , 1:2])$response
  expect_equal(both[["fac.1ens"]], rowMeans(one[, 1:5]), ignore_attr = TRUE)
  fit <- tuned("binomial", "pca")
  newx <- fit$newx
  newx[1:2, ] <- 0
  one <- predict(fit$object, newx[1:2, ], type = "response")
  all <- predict(fit$object, newx, type = "response")
  expect_equal(one, all[1:2, ], ignore_attr = TRUE)
})

test_that("very small values in new data are not treated as zeros", {
  for (model in c("parafac", "parafac2")) {
     dat <- makedata(model)
     weights <- function(by) {
       x <- shrink(shrink(dat$x, 1:60, by), 46, 0.01)
       object <- tfit(subobs(x, 1:45), dat$y[1:45], model)
       return(predict(object, subobs(x, 46), type = "classify.weights")[[1]])
     }
     expect_equal(weights(1e-11), weights(1), tolerance = 1e-4, 
                  ignore_attr = TRUE, label = model)
  }
})

test_that("a zero weight does not stop a Parafac2 projection early", {
  for (modes in 3:4) {
     for (seed in c(c(45, 49)[modes - 2], 1:100)) {
        dat <- makedata("parafac2", modes, seed = seed)
        object <- tfit(dat$x[1:45], dat$y[1:45], "parafac2", nfac = modes, 
                       modes = modes)
        B <- object$Bweights[[1]]
        flat <- dat$x[46:60]
        if (modes == 4) {
          B <- multiway::krprod(object$Cweights[[1]], B)
          flat <- lapply(flat, function(xk) matrix(xk, nrow(xk)))
        }
        hand <- t(sapply(flat, project2, B = B, 
                         factors = chol(object$Phi[[1]])))
        if (any(hand == 0)) {break}
     }
     expect_true(any(hand == 0))
     expect_silent(
       out <- sapply(dat$x[46:60], function(xk) {
                set.seed(1)
                out <- predict(object, list(xk), type = "classify.weights")
                return(out[[1]] * object$sscales[[1]] + 
                         object$scenters[[1]])}))
     expect_equal(t(out), hand, ignore_attr = TRUE, tolerance = 0.01)
  }
})

test_that("rounding error in 'Phi' does not stop a Parafac2 projection", {
  for (modes in 3:4) {
     fit <- tuned("binomial", "parafac2", modes)
     object <- fit$object
     project <- function(Phi) {
       object$Phi[[2]] <- Phi
       set.seed(1)
       return(predict(object, fit$newx, type = "classify.weights")[[2]])
     }
     Phi <- matrix(1, 2, 2)
     expected <- project(Phi)
     expect_true(all(is.finite(expected)))
     expect_no_warning(out <- project(Phi - diag(1e-14, 2)))
     expect_equal(out, expected, tolerance = 1e-4)
  }
})

test_that("features in 'newdata.z' are used", {
  dat <- makedata("pca")
  z <- cbind(rnorm(60, 5), rnorm(60, 10, 3))
  object <- tfit(dat$x[1:45, ], dat$y[1:45], "pca", z = z[1:45, ])
  out <- predict(object, dat$x[46:60, ], newdata.z = z[46:60, ], 
                 type = "classify.weights")[[1]]
  hand <- scale(z[46:60, ], colMeans(z[1:45, ]), apply(z[1:45, ], 2, sd))
  expect_equal(out[, 3:4], hand, ignore_attr = TRUE)
  new <- dat$x[46:60, ]
  expect_error(predict(object, new, type = "prob"), "was not provided")
  expect_error(predict(object, new, newdata.z = z[1:15, 1, drop = FALSE], 
                       type = "prob"), "same number of \\s+features as the")
  expect_error(predict(object, new, newdata.z = z[1:9, ], type = "prob"), 
               "number of \\s+observations")
  bad <- list(list("class 'matrix'", data.frame(z[46:60, ])), 
              list("NaN or Inf", replace(z[46:60, ], 3, Inf)), 
              list("NaN or Inf", replace(z[46:60, ], 3, NaN)), 
              list("contain missing", replace(z[46:60, ], 3, NA)),
              list("must be numeric", replace(z[46:60, ], 3, "a")), 
              list("must be numeric", z[46:60, ] + 1i), 
              list("two modes", z[46:60, 1]))
  for (arg in bad) {
     expect_error(predict(object, new, newdata.z = arg[[2]], type = "prob"), 
                  arg[[1]])
  }
  object <- tfit(dat$x[1:45, ], dat$y[1:45], "pca")
  expect_error(predict(object, new, newdata.z = z[46:60, ], type = "prob"), 
               "'z' from the \\s+'tunecpfa' object is NULL")
})

test_that("one component can be used with additional features", {
  for (model in c("parafac", "parafac2", "pca")) {
     dat <- makedata(model)
     z <- cbind(rnorm(60, 5), rnorm(60, 10, 3))
     object <- tfit(dat$x, dat$y, model, nfac = 1, z = z, 
                    method = c("PLR", "SVM"))
     out <- lapply(c("classify.weights", "prob"), function(type) {
              set.seed(1)
              return(predict(object, dat$x, newdata.z = z, type = type))})
     expect_equal(dim(out[[1]][[1]]), c(60, 3))
     hand <- predict(object$opt.model[[1]][[1]], cbind(out[[1]][[1]], 0), 
                     s = "lambda.min", type = "response")
     expect_equal(out[[2]]$fac.1plr, as.numeric(hand), label = model)
     expect_gt(cor(out[[2]]$fac.1svm, as.numeric(hand)), 0.5)
  }
})

test_that("names of features do not change predictions (bug 10)", {
  dat <- makedata("pca")
  z <- cbind(rnorm(60, 5), rnorm(60, 10, 3))
  named <- z
  colnames(named) <- c("age", "dose")
  object <- tfit(dat$x[1:45, ], dat$y[1:45], "pca", method = allmethods, 
                 z = named[1:45, ])
  for (type in c("response", "prob")) {
     out <- lapply(list(z, named), function(m) {
              set.seed(1)
              return(predict(object, dat$x[46:60, ], newdata.z = m[46:60, ], 
                             type = type))})
     expect_length(out[[1]], 6)
     expect_equal(out[[2]], out[[1]], label = type)
  }
})

test_that("columns with the same names are matched by name (bug 78)", {
  dat <- makedata("pca")
  x <- dat$x
  z <- cbind(rnorm(60, 5), rnorm(60, 10, 3), rnorm(60))
  colnames(x) <- paste0("v", 1:ncol(x))
  colnames(z) <- c("age", "dose", "visits")
  new <- 46:60
  for (cmode in 1:2) {
     turn <- function(m) if (cmode == 1) m else t(m)
     object <- tfit(turn(x[1:45, ]), dat$y[1:45], "pca", z = z[1:45, ], 
                    cmode = cmode)
     run <- function(newx, newz) {
       predict(object, turn(newx), newdata.z = newz, type = "prob")[[1]]
     }
     hand <- run(x[new, ], z[new, ])
     expect_equal(run(x[new, ncol(x):1], z[new, c(3, 1, 2)]), hand)
     for (names in list(NULL, c("a", "b", "c"), c("age", "age", "dose"))) {
        other <- z[new, ]
        colnames(other) <- names
        expect_equal(run(unname(x[new, ]), other), hand)
     }
  }
  colnames(z) <- c("age", "age", "dose")
  object <- tfit(x[1:45, ], dat$y[1:45], "pca", z = z[1:45, ])
  expect_equal(predict(object, x[new, ], newdata.z = z[new, ], type = "prob"), 
               predict(object, x[new, ], newdata.z = unname(z[new, ]), 
                       type = "prob"))
})

test_that("predict() rejects invalid input", {
  expect_error(predict(tuned("gaussian")$object, type = "prob"), 
               "cannot be 'prob'")
  fit <- tuned()
  object <- fit$object
  x <- fit$newx
  expect_error(predict.tunecpfa(1), "must be of class 'tunecpfa'")
  expect_error(predict(object, x), "length equal to 1")
  expect_error(predict(object, x, type = "class"), "must be 'response'")
  for (method in list(character(0), "LDA", c("PLR", "LDA"))) {
     expect_error(predict(object, x, method = method, type = "prob"), 
                  "'method' contains")
  }
  expect_error(predict(object, replace(x, 1, NA), type = "prob"), 
               "contain missing")
  expect_error(predict(object, replace(x, 1, Inf), type = "prob"), 
               "contain NaN or Inf")
  expect_error(predict(object, replace(x, 1, "a"), type = "prob"), 
               "'newdata' must be numeric")
  expect_error(predict(object, x[-1, , ], type = "prob"), "Number of levels")
  expect_error(predict(object, x[, -1, ], type = "prob"), "Number of levels")
  expect_error(predict(object, x[, , 1], type = "prob"), "matrix")
  for (model in c("parafac", "parafac2")) {
     for (modes in 3:4) {
        expect_error(predict(tuned("binomial", model, modes)$object, 
                             makedata(model, 7 - modes)$x, type = "prob"), 
                     "same number of modes")
     }
     empty <- array(0, c(dim(makedata("parafac")$x)[1:2], 0))
     expect_error(predict(tuned("binomial", model)$object, empty, 
                          type = "prob"), "at least one observation")
  }
  x <- makedata(modes = 4)$x
  y <- makedata()$y
  object <- tfit(x, y, "pca", cmode = 4)
  expect_error(predict(object, x[, , 1, ], type = "prob"), 
               "same number of modes")
  expect_error(predict(object, x[, 1, 1, ], type = "prob"), 
               "same number of modes")
  object <- tfit(x[, , 1, ], y, "pca", cmode = 3)
  expect_error(predict(object, x[, 1, 1, ], type = "prob"), 
               "same number of modes")
  object <- tuned("binomial", "pca")$object
  expect_error(predict(object, matrix(0, 3, 10), type = "prob"), 
               "Number of variables")
  expect_error(predict(object, as.data.frame(matrix(0, 3, 11)), 
                       type = "prob"), "of class 'list'")
  expect_error(predict(object, 1:11, type = "prob"), 
               "cannot be of a different class")
})

test_that("new data for PCA contain at least one observation (bug 80)", {
  none <- "at least one observation"
  x <- makedata("pca")$x
  y <- makedata("pca")$y
  object <- tuned("binomial", "pca")$object
  for (method in allmethods) {
     expect_error(predict(object, x[0, ], method = method, type = "prob"), none)
  }
  expect_error(enscpfa(object, x[0, ], method = c("PLR", "SVM")), none)
  expect_error(predict(object, x[, 0], type = "prob"), "Number of variables")
  object <- tfit(t(x), y, "pca", cmode = 2)
  expect_error(predict(object, t(x)[, 0], type = "prob"), none)
  expect_error(predict(object, t(x)[0, ], type = "prob"), "Number of variables")
  x <- makedata()$x
  for (cmode in 1:3) {
     xnew <- aperm(x, append(1:2, 3, after = cmode - 1))
     object <- tfit(xnew, y, "pca", cmode = cmode)
     size <- replace(dim(xnew), cmode, 0)
     expect_error(predict(object, array(0, size), type = "prob"), none)
     size <- replace(dim(xnew), cmode %% 3 + 1, 0)
     expect_error(predict(object, array(0, size), type = "prob"), 
                  "Number of variables")
  }
})

test_that("new data for PCA have the modes of the original data (bug 90)", {
  dat <- makedata()
  flat <- t(matrix(dat$x, 30))
  modes <- "same number of modes"
  for (cmode in 1:3) {
     dims <- function(others, nobs = 7) append(others, nobs, after = cmode - 1)
     x <- aperm(dat$x, dims(1:2, 3))
     object <- tfit(x, dat$y, "pca", method = c("PLR", "SVM"), cmode = cmode)
     expect_equal(object$origdim, dims(6:5, 60))
     expect_equal(object$xdim, c(60, 30))
     for (new in list(flat[1:7, ], t(flat[1:7, ]), flat[1:30, ], 
                      array(0, dims(c(3, 2, 5))))) {
        expect_error(predict(object, new, type = "prob"), modes)
        expect_error(enscpfa(object, new), modes)
     }
     expect_error(predict(object, array(0, dims(5:6)), type = "prob"), 
                  "same number of levels")
     out <- predict(object, x, type = "prob")
     object$origdim <- NULL
     expect_equal(predict(object, x, type = "prob"), out)
  }
  object <- tfit(flat, dat$y, "pca")
  expect_error(predict(object, array(0, c(7, 6, 5)), type = "prob"), modes)
  object <- tfit(t(flat), dat$y, "pca", cmode = 2)
  expect_error(predict(object, array(0, c(6, 7, 5)), type = "prob"), modes)
})

test_that("output can be saved, and used in another session", {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  for (family in c("binomial", "gaussian")) {
     dat <- tuned(family)
     saveRDS(dat$object, path)
     loaded <- readRDS(path)
     types <- c("response", "classify.weights")
     if (family == "binomial") {types <- c(types, "prob")}
     for (type in types) {
        expect_equal(predict(loaded, dat$newx, type = type), 
                     predict(dat$object, dat$newx, type = type), label = type)
     }
  }
  object <- aligned()
  saveRDS(object, path)
  importance <- function(x) {
    set.seed(1)
    return(pficpfa(x, nshuffles = 2))
  }
  expect_equal(importance(readRDS(path)), importance(object))
})