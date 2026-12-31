reorder <- 
  function(object, rep, w, ord) 
{
    swap <- function(mat) {
      mat[, seq_along(ord)] <- mat[, ord]
      for (name in c("scaled:center", "scaled:scale")) {
         if (is.null(attr(mat, name))) {next}
         attr(mat, name)[seq_along(ord)] <- attr(mat, name)[ord]
      }
      return(mat)
    }
    parts <- c("Atrain.weights", "Btrain.weights", "Classtrain.weights")
    if (object$lxdim == 4) {parts <- c(parts, "Ctrain.weights")}
    for (part in parts) {
       mat <- object$train.weights[[part]][[rep]][[w]]
       if (is.list(mat)) {
         mat <- lapply(mat, function(m) m[, ord])
       } else {
         mat <- swap(mat)
       }
       object$train.weights[[part]][[rep]][[w]] <- mat
    }
    if (object$model == "parafac2") {
      phi <- object$train.weights$Phitrain[[rep]][[w]]
      object$train.weights$Phitrain[[rep]][[w]] <- phi[ord, ord]
    }
    object$predweights[[rep]][[w]] <- swap(object$predweights[[rep]][[w]])
    return(object)
}

settings <- list(c("parafac", 3), c("parafac", 4), c("parafac2", 3), 
                 c("parafac2", 4))

test_that("cutback() replaces the columns of components only", {
  full <- matrix(1:12, 3)
  new <- matrix(101:106, 3)
  expect_equal(cutback(full, new, 2), cbind(new, full[, 3:4]))
  expect_equal(cutback(full[1, , drop = FALSE], new[1, ], 2), 
               matrix(c(101, 104, 7, 10), 1))
})

test_that("cutback() moves means and standard deviations of components", {
  set.seed(1)
  full <- scale(matrix(rnorm(20, 1:20), 5))
  ord <- c(3, 1, 2)
  out <- cutback(full, full[, ord], 3, ord)
  for (name in c("scaled:center", "scaled:scale")) {
     expect_equal(attr(out, name), attr(full, name)[c(ord, 4)])
  }
  expect_equal(cutback(full, full[, 1:3], 3), full)
})

test_that("alignmod() finds the order of the components", {
  set.seed(2)
  A <- matrix(rnorm(18), 6)
  B <- matrix(rnorm(15), 5)
  C <- matrix(rnorm(12), 4)
  Phi <- crossprod(matrix(rnorm(12), 4))
  ord <- c(3, 1, 2)
  signs <- diag(c(1, -1, 1))
  back <- order(ord)
  for (fourway in c(FALSE, TRUE)) {
     for (isp2 in c(FALSE, TRUE)) {
        base <- list(A = A, B = B, C = C)
        new <- list(A = A[, ord] %*% signs, B = B[, ord] %*% signs, 
                    C = C[, ord], predw = matrix(ord, 1), Phi = Phi[ord, ord],
                    D = matrix(ord, 2, 3, byrow = TRUE))
        if (isp2 == TRUE) {new$A <- list(A[, ord], 2 * A[, ord])}
        out <- alignmod(base, new, 3, isp2 = isp2, fourway = fourway)
        expect_equal(out$changeorder, back)
        expect_equal(abs(out$B), abs(B))
        expect_equal(out$C, C)
        expect_equal(as.numeric(out$predw), 1:3)
        expect_equal(out$finalB, rep(1, 3))
        if (isp2 == TRUE) {
          expect_equal(out$A, list(A, 2 * A))
          expect_equal(out$Phi, Phi)
        } else {
          expect_equal(abs(out$A), abs(A))
        }
        if (fourway == TRUE) {
          expect_equal(out$D, matrix(1:3, 2, 3, byrow = TRUE))
        }
     }
  }
})

test_that("alignmod() works when a mode has one level (bug 40)", {
  set.seed(3)
  one <- matrix(1:3, 1)
  many <- matrix(rnorm(18), 6)
  ord <- c(3, 1, 2)
  for (level in c("A", "B", "C")) {
     base <- list(A = many, B = many^2, C = many^3)
     base[[level]] <- one
     new <- lapply(base, function(mat) mat[, ord, drop = FALSE])
     new <- c(new, list(D = many[, ord], predw = many[, ord], Phi = diag(3)))
     out <- alignmod(base, new, 3, isp2 = FALSE, fourway = TRUE)
     expect_equal(out[names(base)], base)
     expect_equal(out[c("D", "predw")], list(D = many, predw = many))
     new$A <- list(new$A)
     if (level != "A") {
       out <- alignmod(base, new, 3, isp2 = TRUE, fourway = TRUE)
       expect_equal(out[c("B", "C")], base[c("B", "C")])
     }
     if (level != "C") {
       new$A <- new$A[[1]]
       out <- alignmod(base, new, 3, isp2 = FALSE, fourway = FALSE)
       expect_equal(out[names(base)], base)
     }
  }
  new <- list(A = list(many), B = one, C = many, predw = many, Phi = diag(3))
  out <- alignmod(list(B = one), new, 3, isp2 = TRUE, fourway = FALSE)
  expect_equal(out$B, one)
})

test_that("alignmod() works for a component with weights of zero", {
  set.seed(2)
  full <- list(A = matrix(rnorm(18), 6), B = matrix(rnorm(15), 5), 
               C = matrix(rnorm(12), 4))
  ord <- c(3, 1, 2)
  for (fourway in c(FALSE, TRUE)) {
     for (isp2 in c(FALSE, TRUE)) {
        for (mode in names(full)) {
           for (both in c(FALSE, TRUE)) {
              base <- full
              if (both == TRUE) {base[[mode]][, 2] <- 0}
              new <- lapply(full, function(mat) mat[, ord])
              new[[mode]][, ord == 2] <- 0
              if (isp2 == TRUE) {new$A <- list(new$A)}
              new <- c(new, list(predw = matrix(ord, 1), Phi = diag(ord), 
                                 D = matrix(ord, 1)))
              out <- alignmod(base, new, 3, isp2 = isp2, fourway = fourway)
              expect_equal(out$changeorder, order(ord), label = mode)
              expect_equal(out$predw, matrix(1:3, 1), label = mode)
              if (fourway == TRUE) {
                expect_equal(out$D, matrix(1:3, 1), label = mode)
              }
              expect_equal(out$finalB, c(1, (mode != "B") + 0, 1), label = mode)
           }
        }
     }
  }
})

test_that("postalign() works for a component with weights of zero", {
  for (s in settings) {
     object <- replicated("binomial", s[1], as.numeric(s[2]))
     target <- object$targetmod[2]
     moved <- setdiff(1:3, target)[1]
     changed <- reorder(object, moved, 2, 2:1)
     changed$train.weights$Btrain.weights[[moved]][[2]][, 1] <- 0
     out <- postalign(changed)
     expect_true(all(is.finite(out$tccb$nfac2)))
     expect_true(all(is.finite(unlist(out$object$train.weights))))
     expect_equal(abs(cor(out$object$predweights[[moved]][[2]], 
                          object$predweights[[moved]][[2]])) > 0.999, 
                  diag(2) == 1)
  }
})

test_that("postalign() restores the order of the components", {
  skip_on_cran()
  for (s in settings) {
     object <- replicated("binomial", s[1], as.numeric(s[2]))
     target <- object$targetmod[2]
     moved <- setdiff(1:3, target)[1]
     if (s[1] == "parafac2") {
       object$train.weights$Phitrain[[moved]][[2]][2, 2] <- 2
     }
     changed <- reorder(object, moved, 2, 2:1)
     expect_false(isTRUE(all.equal(changed$predweights, object$predweights)))
     out <- postalign(changed)
     expect_equal(out$object$predweights, object$predweights)
     expect_equal(out$object$train.weights, object$train.weights)
     expect_equal(out$targetmod, object$targetmod)
     change <- out$changeorders$nfac2
     expect_equal(change[change[, 1] == moved, 2:3], 2:1)
     expect_equal(change[change[, 1] != moved, 2:3], 1:2)
  }
})

test_that("alignment works for one test observation or one row in a level", {
  skip_on_cran()
  for (s in settings) {
     dat <- makeequal(s[1])
     modes <- as.numeric(s[2])
     if (modes == 4) {dat <- makedata(s[1], modes)}
     x <- dat$x
     if (s[1] == "parafac2") {
       if (modes == 3) {
         firstrow <- function(m) m[1, , drop = FALSE]
       } else {
         firstrow <- function(m) m[1, , , drop = FALSE]
       }
       x[c(3, 10, 60)] <- lapply(x[c(3, 10, 60)], firstrow)
     }
     fits <- lapply(c(FALSE, TRUE), function(align) {
               splits(x, dat$ynum, s[1], nfac = 3, nrep = 4, ratio = 0.98, 
                      family = "gaussian", modes = modes, seeds = 1:4, 
                      align = align)})
     orders <- fits[[2]]$changeorders$nfac3
     expect_true(any((orders[, 2] != 1) | (orders[, 3] != 2)))
     for (r in 1:nrow(orders)) {
        i <- orders[r, 1]
        ord <- orders[r, -1]
        pred <- lapply(fits, function(fit) fit$predweights[[i]][[1]])
        expect_equal(dim(pred[[2]]), c(1, 3))
        expect_equal(pred[[2]], pred[[1]][, ord, drop = FALSE], 
                     ignore_attr = TRUE)
        amat <- lapply(fits, function(fit) {
                  fit$train.weights$Atrain.weights[[i]][[1]]})
        if (s[1] == "parafac2") {
          expected <- lapply(amat[[1]], function(m) m[, ord, drop = FALSE])
          expect_equal(amat[[2]], expected)
        } else {
          expect_equal(amat[[2]], amat[[1]][, ord])
        }
     }
  }
})

test_that("postalign() uses the replication most similar to the others", {
  congruence <- function(x, y) {
    return(abs(crossprod(x, y) / sqrt(outer(colSums(x^2), colSums(y^2)))))
  }
  for (s in settings) {
     object <- replicated("binomial", s[1], as.numeric(s[2]))
     set.seed(4)
     modes <- "Btrain.weights"
     if (s[1] == "parafac") {modes <- c(modes, "Atrain.weights")}
     if (s[2] == 4) {modes <- c(modes, "Ctrain.weights")}
     targets <- NULL
     for (i in 1:30) {
        changed <- object
        for (mode in modes) {
           for (k in 1:3) {
              mat <- object$train.weights[[mode]][[k]][[2]]
              noise <- rnorm(length(mat), sd = runif(1) * sd(mat))
              changed$train.weights[[mode]][[k]][[2]] <- mat + noise
           }
        }
        difference <- matrix(0, 3, 3)
        for (j in 1:3) {
           for (k in 1:3) {
              each <- lapply(changed$train.weights[modes], function(w) {
                        congruence(w[[j]][[2]], w[[k]][[2]])})
              alike <- Reduce("*", each)
              total <- max(sum(diag(alike)), sum(diag(alike[, 2:1])))
              difference[j, k] <- 2 - total
           }
        }
        targets[i] <- which.min(rowSums(difference))
        expect_equal(postalign(changed)$targetmod[2], targets[i])
     }
     expect_setequal(targets, 1:3)
  }
})

test_that("cpfa() stores alignment results when 'align' is TRUE", {
  skip_on_cran()
  dat <- makeequal()
  z <- matrix(rnorm(60), dimnames = list(NULL, "age"))
  plain <- splits(dat$x, dat$y, nfac = c(1, 3), z = z, seeds = 1:3)
  object <- splits(dat$x, dat$y, nfac = c(1, 3), z = z, seeds = 1:3, 
                   align = TRUE)
  expect_false(plain$aligned)
  expect_true(object$aligned)
  expect_equal(object$measure, plain$measure)
  expect_true(is.na(object$targetmod[1]))
  expect_true(object$targetmod[2] %in% 1:3)
  expect_named(object$changeorders, c("nfac1", "nfac3"))
  expect_null(object$changeorders$nfac1)
  change <- object$changeorders$nfac3
  expect_true(any(change[, 2:4] != rep(1:3, each = 2)))
  expect_equal(sort(c(change[, 1], object$targetmod[2])), 1:3)
  expect_equal(object$tccb$nfac3[, 1], change[, 1])
  expect_true(all(object$tccb$nfac3[, 2:4] > 0.99))
  first <- plain$train.weights
  second <- object$train.weights
  for (k in 1:2) {
     i <- change[k, 1]
     ord <- c(change[k, 2:4], 4)
     expect_equal(object$predweights[[i]][[2]], ignore_attr = TRUE, 
                  plain$predweights[[i]][[2]][, ord])
     expect_equal(second$Classtrain.weights[[i]][[2]], ignore_attr = TRUE, 
                  first$Classtrain.weights[[i]][[2]][, ord])
     for (mode in c("Atrain.weights", "Btrain.weights")) {
        expect_equal(second[[mode]][[i]][[2]], 
                     first[[mode]][[i]][[2]][, ord[1:3]])
        target <- second[[mode]][[object$targetmod[2]]][[2]]
        similar <- abs(cor(second[[mode]][[i]][[2]], target))
        expect_equal(max.col(similar), 1:3)
     }
  }
  i <- object$targetmod[2]
  expect_equal(object$predweights[[i]], plain$predweights[[i]])
})

test_that("postalign() rejects invalid input", {
  expect_error(postalign(1), "must be of class 'wrapcpfa'")
  expect_error(postalign(replicated("binomial", "pca")), 
               "only be implemented for Parafac")
  dat <- makedata()
  expect_error(postalign(splits(dat$x, dat$y, nrep = 1)), 
               "two or more replications")
})