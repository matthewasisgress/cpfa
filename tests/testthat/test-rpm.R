test_that("rpm() gives the values of a hand calculation", {
  known <- c(1, 2, 3, 4, 10)
  predicted <- c(2, 2, 1, 4, 13)
  out <- rpm(known, predicted)
  expect_named(out, c("mse", "rmse", "mae", "mdae", "rsq", "cor"))
  expect_equal(out$mse, 14 / 5)
  expect_equal(out$rmse, sqrt(14 / 5))
  expect_equal(out$mae, 6 / 5)
  expect_equal(out$mdae, 1)
  expect_equal(out$rsq, 1 - 14 / 50)
  expect_equal(out$cor, cor(known, predicted))
})

test_that("rpm() uses the known values in 'x' as the reference for R-squared", {
  known <- c(1, 2, 3, 4)
  expect_equal(rpm(known, rep(2.5, 4))$rsq, 0)
  expect_lt(rpm(known, rev(known))$rsq, 0)
  expect_false(isTRUE(all.equal(rpm(known, known / 2)$rsq, 
                                rpm(known / 2, known)$rsq)))
})

test_that("rpm() returns NA when a value is undefined", {
  out <- rpm(c(3, 3, 3), c(1, 2, 3))
  expect_equal(out$mse, 5 / 3)
  expect_true((is.na(out$rsq)) && (is.na(out$cor)))
  expect_silent(out <- rpm(c(1, 2, 3), c(2, 2, 2)))
  expect_equal(out$rsq, 0)
  expect_true(is.na(out$cor))
  out <- rpm(c(1, 2, 2), c(1, 1, 3))
  expect_equal(c(out$rsq, out$cor), c(1 - 2 / (2 / 3), 0.5))
})

test_that("rpm() rejects invalid input", {
  expect_error(rpm(factor(1:2), 1:2), "'x' must be of class")
  expect_error(rpm(1:2, c("1", "2")), "'y' must be of class")
  expect_error(rpm(c(1, NA), 1:2), "'x' cannot contain missing")
  expect_error(rpm(1:2, c(1, NA)), "'y' cannot contain missing")
  expect_error(rpm(c(1, Inf), 1:2), "'x' cannot contain infinite")
  expect_error(rpm(1:2, c(-Inf, 1)), "'y' cannot contain infinite")
  expect_error(rpm(1:2, 1:3), "same length")
  expect_error(rpm(numeric(0), numeric(0)), "at least one value")
})

test_that("rpm.all() applies rpm() to each column", {
  known <- c(1, 2, 3, 4)
  x <- data.frame(a = known, b = c(1, 2, 3, 8))
  out <- rpm.all(x, known)
  expect_equal(rownames(out), c("a", "b"))
  expect_equal(out$mse, c(0, 4))
  expect_equal(out["b", ], rpm(known, x$b), ignore_attr = TRUE)
  expect_error(rpm.all(known, known), "'data.frame'")
  expect_error(rpm.all(x, factor(known)), "'y' must be of class 'numeric' or")
  expect_error(rpm.all(x, 1:3), "one row for each value")
  expect_error(rpm.all(data.frame(a = c(1, NA)), 1:2), "'x' cannot .* missing")
  expect_error(rpm.all(data.frame(a = 1:2), c(1, NA)), "'y' cannot .* missing")
  expect_error(rpm.all(data.frame(a = 1:2, b = c(1, Inf)), 1:2), 
               "'x' cannot contain infinite")
  expect_error(rpm.all(data.frame(a = 1:2), c(1, Inf)), 
               "'y' cannot contain infinite")
  expect_error(rpm.all(data.frame(a = 1:2, b = c("1", "2")), 1:2), 
               "'x' must only contain columns")
  expect_error(rpm.all(x[, 0], known), "at least one column")
  expect_error(rpm.all(x[0, ], numeric(0)), "at least one value")
  colnames(x) <- c("a", "a")
  expect_error(rpm.all(x, known), "unique column names")
})