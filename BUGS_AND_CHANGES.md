# cpfa 1.4.0: bugs fixed and changes made

This document compares **cpfa** 1.3.3 with the modified source in this folder, which is now numbered 1.4.0. It covers every bug found, every change made, and how each was checked. A shorter version is in `ChangeLog`.

## Summary

- **Bugs:** 28 problems were found, and all are fixed. Nine of them gave wrong results without any error or warning (section 1). Nine stopped with an error on valid input (section 2). Ten are missing input checks, clean-up after errors, or help-file mistakes (section 3).
- **Regression:** `cpfa()` and its related functions now accept `family = "gaussian"` for a numeric response (section 4). RDA is the only one of the six methods that cannot do this, because it needs class labels.
- **Existing results:** For classification input that already worked, results are unchanged. All 1,632 compared results are identical to those from 1.3.3 (section 6).
- **Existing code:** Some input that used to be accepted now gives an error or a warning (section 5).

## 1. Bugs that gave wrong results without a warning

The appendix has a short script that shows each of these in 1.3.3.

**1. Factor levels that are not in increasing order** (`cpfa()`, `tunecpfa()`)

- *Problem:* The check on `y` sorted the levels before comparing them, so any order passed. SVM, RF, and NN then disagreed with the rest of the code about which class was which.
- *Example with two classes:* With levels `c("1", "0")` and otherwise identical data, test accuracy fell from .90 to .10 for SVM, from .80 to .18 for RF, and from .88 to .13 for NN.
- *Example with 11 classes:* `factor(as.character(labels))` sorts the levels as 0, 1, 10, 2, and so on. SVM accuracy fell from .98 to .18.
- *Fix:* An error now explains how to reorder the levels (`R/famcheck.R`).

**2. Cross-validation folds with one observation** (all methods except PLR)

- *Problem:* This occurs with leave-one-out cross-validation, or whenever `nfolds` is more than half the number of observations. R turned the one-row matrix into a column, so predictions used the wrong data.
- *Example:* The leave-one-out error was .56 for NN and .50 for GBM. Calculated by hand, it is .17 and .21. SVM, RF, and RDA stopped with an error.
- *Fix:* All six methods now work (`R/kcv.*.R`). NN gives .17. GBM gives .25, where the remaining difference from .21 is one observation and comes from random subsampling.

**3. Permutation importance when a test split lacks a class** (`pficpfa()`)

- *Problem:* `pficpfa()` did not tell `cpm()` which classes exist. If only two of three classes appeared in a test split, the binary formulas were used.
- *Example:* The true positive rate was 1 when it is undefined, and the false positive rate was .33 instead of .11. If the split and the predictions shared a single class, the function stopped with an error.
- *Fix:* All class levels are now used (`R/pficpfa.R`). Measures that are undefined for a split are now counted as missing, so `nvalid` can be lower than before.

**4. Column order of SVM class probabilities** (`predict()` with `type = "prob"` and three or more classes)

- *Problem:* Columns followed the order in which the classes first appear in the training data (e.g., 0, 2, 1), because **e1071** stores them that way. Columns for the other methods are always in the order 0, 1, 2.
- *Example:* Choosing the class with the highest probability gave an accuracy of .38, while `type = "response"` gave .73.
- *Fix:* Columns are now in class order, and both give .73 (`R/predict.tunecpfa.R`). Results from `cpfa()` were not affected.

**5. New data for PCA with observations in columns** (`predict()` after `tunecpfa()` with `cmode = 2`)

- *Problem:* `newdata` was not transposed. This gave an error when the dimensions differed and wrong predictions when they matched.
- *Example:* With a square matrix, component scores differed from the correct values by up to 2.25.
- *Fix:* `newdata` is now transposed, and the difference is 0 (`R/predict.tunecpfa.R`). Results from `cpfa()` were not affected.

**6. `cpm()` with one factor and one numeric vector**

- *Problem:* The help file allows this, but factor codes start at 1 and the numeric labels start at 0. A two-class problem became a three-class table.
- *Example:* The true positive rate was NaN instead of .75, and the false positive rate was .17 instead of .25.
- *Fix:* The factor is now converted to codes that start at 0 (`R/cpm.R`).

**7. Plots for PCA on three-way and four-way arrays** (`plotcpfa()` with `cmode = 2`)

- *Problem:* The array had already been unfolded with observations in rows, but it was transposed again. The plot showed scores for the 60 observations instead of loadings for the 42 variables.
- *Fix:* `cmode` is now ignored in this case (`R/plotcpfa.R`).

**8. Two-fold cross-validation with your own `lambda` values** (PLR with `nfolds = 2`)

- *Problem:* **glmnet** sorts `lambda` from largest to smallest, but errors were matched to the values in the order they were supplied.
- *Example:* Supplying the same values in increasing order selected 3.00 instead of 0.01, and training accuracy fell from .88 to .50.
- *Fix:* The order no longer matters (`R/kcv.plr.R`). Three or more folds were not affected.

**9. `cpm()` dropped labels that are missing from `level`**

- *Problem:* Observations with those labels were removed without a warning.
- *Example:* Two of six observations were misclassified and had labels outside of `level`. The function reported an error of 0 and an accuracy of 1.
- *Fix:* This is now an error (`R/cpm.R`).

## 2. Bugs that stopped with an error on valid input

All of these now work.

| # | Input | Error in 1.3.3 | File |
|---|---|---|---|
| 10 | Column names on `z`, with RF | `subscript out of bounds` | `tunecpfa.R`, `predict.tunecpfa.R` |
| 11 | `cpfa()` with `family` left out or abbreviated (e.g., `"bin"`), then `pficpfa()` | `the condition has length > 1`, or `Input 'x' cannot contain missing values` | `cpfa.R`, `pficpfa.R` |
| 12 | A test split with one observation | Varied by model, e.g., `Input 'newdata' cannot be of class 'matrix'` | `cpfa.R`, `predict.tunecpfa.R` |
| 13 | `foldid` in `tunecpfa()` when `cmode` is not the last mode | `Input 'foldid' must match number of levels in classification mode` | `tunecpfa.R` |
| 14 | Your own cluster in `cl`, without **multiway** loaded on its workers | `object 'parafac_3way' of mode 'function' was not found` | `tunecpfa.R`, `plotcpfa.R` |
| 15 | Factor columns in `cpm.all()` | `Input 'y' must be of class 'numeric', 'factor', or 'integer'` | `cpm.all.R` |
| 16 | `plotcpfa()` on output made with `type.out = "measures"` | `all values are 'NA'` | `plotcpfa.R` |
| 17 | `simcpfa(nclass = NULL)`, which should default to 2 | `missing value where TRUE/FALSE needed` | `simcpfa.R` |
| 18 | Repeated values in `method` or `nfac` | `length of 'dimnames' [1] not equal to array extent` | `cpfa.R`, `tunecpfa.R` |

## 3. Input checks, clean-up, and help files

| # | Problem in 1.3.3 | Now |
|---|---|---|
| 19 | A misplaced parenthesis, `any(as.numeric(prior)) < 0`, meant negative and zero priors were not caught. `prior = c(0, 1)` ran with an infinite weight. | Error: priors must be positive |
| 20 | `foldid` values other than 1 through `nfolds` (e.g., 0, 1, 2) gave unclear errors for all six methods. | Clear error |
| 21 | A `ratio` that left no test observations gave an unclear error. | Clear error |
| 22 | After an error in a parallel run, worker processes kept running (seven in the test). After any parallel run that did not use your own `cl`, your own `%dopar%` code failed with `invalid connection`. | Workers are always stopped, and `%dopar%` works afterwards |
| 23 | PCA with too many components gave `subscript out of bounds`. | Clear error that states the limit |
| 24 | The help files allowed `size = 0` for NN, but it always failed with `no weights to fit`. | `size` must be 1 or greater, in both the code and the help files |
| 25 | The help file for `predict()` said that the default `threshold` comes from class proportions. The code uses 0.5. | Help file corrected, code unchanged |
| 26 | Multiclass GBM relied on **xgboost** returning a matrix. Version 3.2.1.1, used here, does. The [documentation for 1.7](https://www.rdocumentation.org/packages/xgboost/versions/1.7.11.1/topics/predict.xgb.Booster) describes a vector. That version was not available to test. | Both forms are handled |
| 27 | A class with no observations in a training split gave unclear errors for all methods except NN. | Clear error that suggests `stratify = TRUE` |
| 28 | `plotcpfa()` on output made with `light = TRUE` gave `invalid first argument, must be an array`. | Clear error that names `light` as the cause |

## 4. Regression with `family = "gaussian"`

### Example

```r
library(cpfa)
set.seed(5)
data <- simcpfa(arraydim = c(10, 11, 100), model = "parafac", nfac = 2,
                corresp = rep(.6, 2), modes = 3, family = "gaussian")

output <- cpfa(x = data$X, y = data$y, model = "parafac", nfac = 1:2,
               method = c("PLR", "SVM"), family = "gaussian", nfolds = 5,
               parameters = list(gamma = c(.01, .1), cost = c(1, 4)))
output$descriptive$mean
```

### Methods

| Method | Model for a numeric response | Tuning parameters |
|---|---|---|
| PLR | Penalized linear regression (**glmnet**) | `alpha`, `lambda` |
| SVM | Epsilon-regression with a radial kernel (**e1071**) | `gamma`, `cost`, and the new `epsilon` |
| RF | Regression trees (**randomForest**) | `ntree`, `nodesize` |
| NN | Linear output unit, squared error (**nnet**) | `size`, `decay` |
| GBM | Squared error (**xgboost**) | `eta`, `max.depth`, `subsample`, `nrounds` |
| RDA | Not available | |

If `method` is not provided, the five available methods are used. If RDA is requested along with other methods, it is dropped with a warning. If only RDA is requested, there is an error. No other method was added in place of RDA.

### How it works

- **Tuning:** The parameters with the lowest cross-validated mean squared error are selected.
- **Units:** The response in each training set is standardized before tuning, because SVM and NN otherwise depend on its units. Without this, multiplying the response by 1,000 dropped the training R-squared of SVM from .78 to .01. Predictions, errors, and performance measures are returned in the original units.
- **Stored models:** Models in `opt.model`, `lambda`, and `epsilon` are on the standardized scale. The new output elements `ycenter` and `yscale` convert them back. For example, multiply PLR coefficients by `yscale`, and then add `ycenter` to the intercept.
- **Performance measures:** `mse`, `rmse`, `mae`, `mdae` (median absolute error), `rsq`, and `cor`. R-squared compares predictions to the mean of the test set, so it can be negative. Both `rsq` and `cor` are missing when a test split has one observation.
- **Ignored arguments:** `prior`, `stratify`, and `threshold` only apply to classes. Each is ignored with a warning.

### What changed in each function

| Function | Change |
|---|---|
| `cpfa()`, `tunecpfa()` | `family` accepts `"gaussian"`, `parameters` accepts `epsilon`, and output includes `ycenter` and `yscale` |
| `rpm()`, `rpm.all()` | New. Regression versions of `cpm()` and `cpm.all()` |
| `predict()` | Returns predicted values. `type = "prob"` gives an error for regression |
| `print()` | Shows mean squared error |
| `plotcpfa()` | `cmeasure` defaults to `NULL`, which means accuracy for classification and `rmse` for regression |
| `pficpfa()` | Uses the regression measures. Importance is the measure before shuffling minus the measure after, so an important feature is positive for `rsq` and **negative** for `rmse` |
| `simcpfa()` | New last argument `family`. With `"gaussian"`, simulates a numeric response with the correlations in `corresp` |

### Warning about Parafac2

In Parafac2, the signs of all last-mode weights for any single observation can be reversed without changing the fit, unless those weights are constrained ([Helwig, 2013](https://ideas.repec.org/a/spr/psycho/v78y2013i4p725-739.html)). This can make them poor predictors for both classification and regression.

A non-negative constraint on the last mode helps when the true weights are positive. In simulations of this case, test accuracy for PLR was .50 without the constraint and .85 with it. When the true weights had both signs, accuracy was close to chance either way (about .55), because the signs cannot be recovered.

This is a property of the model and not a bug. There is now a warning when the last mode is not constrained to be non-negative, and the help files explain why. Your own examples already use this constraint, so they do not trigger the warning.

## 5. Changes that can affect existing code

**Now an error**

- Factor levels in `y` that are not in the order 0, 1, 2, and so on (bug 1)
- Labels in `cpm()` that are missing from `level` (bug 9)
- The invalid input listed in section 3, most of which already failed in a less clear way

**New warning**

- Parafac2 without a non-negative constraint on the last mode (once per call to `cpfa()`)

**Different output**

- In `cpfa()` output, `family` is now the value that was used, such as `"binomial"`. Before, it was whatever was supplied. `method` is now in uppercase, in a fixed order, and without repeats.
- `cpfa()` and `tunecpfa()` output has two new elements, `ycenter` and `yscale`, which are `NULL` for classification.
- Results affected by the bugs in section 1 are different. Two of these are easy to miss:
  - For SVM with three or more classes, `predict()` with `type = "prob"` can return its columns in a different order than before (bug 4). Code that uses column positions may need a change.
  - `pficpfa()` values can differ, and `nvalid` can be lower (bug 3).

No existing arguments were moved or removed. The default of `cmeasure` in `plotcpfa()` changed from `"acc"` to `NULL`, which still means accuracy for classification.

## 6. How the changes were checked

- **Existing classification results:** 1.3.3 and 1.4.0 were run on the same data and compared. This covered binary and multiclass problems, all three component models, three-way and four-way arrays, additional features, alignment, importance, plots, printing, parallel computing, and simulation. All 1,632 values are identical. Run times and the stored model objects were not compared.
- **Output of `predict()`:** All 180 objects returned for the three component models, two and three classes, the six methods, and every `type` are identical, including row and column names. In a separate test, SVM probabilities differed only in column order, as described in bug 4.
- **Bugs:** Each code bug was reproduced in 1.3.3 and tested again in 1.4.0. The exception is bug 26, which needs an older version of **xgboost**.
- **Regression against direct calls:** For PLR, SVM, and GBM, the cross-validation errors, selected parameters, and predictions match direct calls to **glmnet**, **e1071**, and **xgboost**. RF and NN are random, so they cannot match exactly. Their cross-validation errors were within the range of 20 direct runs.
- **Regression on simulated data:** For all three component models, R-squared on new observations was between .55 and .76. The population value in the simulation is .75.
- **Units:** Multiplying the response by values from 0.0001 to 1,000,000 did not change the selected parameters. Converted back to the original units, predictions agreed to within 0.1 percent.
- **Help files:** Every example runs, including those that CRAN skips.
- **`R CMD check --as-cran`:** No errors, no warnings, and two notes. Both issues were also reported for 1.3.3. One is a gnu.org address that could not be reached from this computer, and the other is about top-level files (see section 7).

All checks used R 4.6.2 on macOS. Windows, Linux, and older versions of R were not tested.

## 7. Noticed but not changed

These are choices for you to make.

- **Package title:** `DESCRIPTION` still says "Classification with Parallel Factor Analysis". You may want to add regression to it.
- **License:** `DESCRIPTION` says GPL (>= 2), but `README.md` says GPL (>= 3).
- **PLR cross-validation error:** With three or more folds, classification error for PLR is weighted by class, while the other methods report unweighted error. In one example, PLR reported .243, and its unweighted error was .260. Cross-validation errors for PLR are therefore not directly comparable to those of other methods when classes are unbalanced. Performance on test sets is not affected.
- **PLR with two folds:** The final model is fit with **glmnet**'s own `lambda` values, so coefficients at a value you supply are interpolated. The difference was small in a test (.4998 instead of .4995).
- **Invalid `type.out`:** If one of two supplied values is invalid, the error appears only at the end of the run.
- **CRAN note:** `R CMD check` notes that `README.html` and `cpfa-logo.png` are not standard top-level files, and that `LICENSE` is not mentioned in `DESCRIPTION`. Adding all three to `.Rbuildignore` removed the note in a test.

## 8. Files

**New**

| File | Purpose |
|---|---|
| `R/rpm.R`, `R/rpm.all.R` | Regression performance measures |
| `R/famcheck.R` | Checks `y` and `family` in one place |
| `R/methcheck.R` | Checks `method`, and handles RDA for regression |
| `R/signcheck.R` | Parafac2 warning |
| `man/rpm.Rd`, `man/rpm.all.Rd` | Help files |
| `BUGS_AND_CHANGES.md` | This document |

**Modified**

- **Code:** `cpfa.R`, `tunecpfa.R`, `predict.tunecpfa.R`, `print.tunecpfa.R`, `pficpfa.R`, `imphelper.R`, `plotcpfa.R`, `simcpfa.R`, `cpm.R`, `cpm.all.R`, and the six `kcv.*.R` files, all in `R/`. `NAMESPACE` has one new import, `registerDoSEQ` from **foreach**.
- **Help files:** all ten existing files in `man/`.
- **Vignette:** `vignettes/cpfa.Rmd` has a new Example 4 with a numeric response.
- **Package files:** `ChangeLog` and `DESCRIPTION` are updated for version 1.4.0, dated 2026-12-24. Your own uncommitted edits to the 1.3.3 entry of `ChangeLog` are kept. `.Rbuildignore` leaves this document out of the package.
- **README:** `README.md` and `README.html` mention regression.

## Appendix: see the silent bugs in 1.3.3

Run this with version 1.3.3 installed, and then with 1.4.0. It takes a few seconds.

```r
library(cpfa)
show <- function(label, expr) {
  out <- try(suppressWarnings(expr), silent = TRUE)
  if (inherits(out, "try-error")) out <- "error"
  cat(label, ": ", paste(out, collapse = "  "), "\n", sep = "")
}
sim <- function(nclass, n = 60) {
  set.seed(1)
  simcpfa(arraydim = c(8, 8, n), nfac = 2, nclass = nclass, corresp = c(.6, .4),
          corrpred = diag(2), meanpred = c(0, 0), smethod = "eigende")
}
d <- sim(2); X <- d$X; y <- d$y; n <- length(y)
pars <- list(alpha = 1, gamma = .1, cost = 1, ntree = 100, nodesize = 5, size = 2,
             decay = 1, eta = .3, max.depth = 1, subsample = .9, nrounds = 100)
run <- function(y, method, ...) {
  set.seed(2)
  tunecpfa(X, y, model = "parafac", nfac = 2, method = method, parameters = pars,
           nstart = 2, verbose = FALSE, ...)
}

# Bug 1: factor levels in the order 1, 0 (same data, same labels)
acc <- function(y) {
  o <- cpfa(X, y, model = "parafac", nfac = 2, nfolds = 5, method = c("PLR", "SVM"),
            family = "binomial", parameters = pars, nstart = 2, verbose = FALSE)
  round(o$descriptive$mean[, "acc"], 2)
}
show("1. accuracy (PLR, SVM), levels 0, 1", acc(y))
show("1. accuracy (PLR, SVM), levels 1, 0", acc(factor(y, levels = c("1", "0"))))

# Bug 2: folds with one observation (leave-one-out cross-validation)
loo <- function(m, k) {
  run(y, m, family = "binomial", nfolds = k, foldid = rep_len(1:k, n))
}
show("2. CV error for NN, 10 folds", round(loo("NN", 10L)$kcv.error$error.nn, 2))
show("2. CV error for NN, leave-one-out", round(loo("NN", n)$kcv.error$error.nn, 2))
show("2. CV error for SVM, leave-one-out", round(loo("SVM", n)$kcv.error$error.svm, 2))

# Bug 3: importance when a small test set contains only one class
o <- cpfa(X, y, model = "parafac", nfac = 2, nrep = 8, ratio = .95, nfolds = 5,
          method = "PLR", family = "binomial", parameters = pars, nstart = 2,
          verbose = FALSE, align = TRUE)
show("3. rows of importance results", nrow(pficpfa(o, nshuffles = 2)))

# Bug 4: columns of SVM class probabilities, three classes
d3 <- sim(3); X3 <- X; X <- d3$X
t3 <- run(d3$y, "SVM", family = "multinomial", nfolds = 5); X <- X3
show("4. columns of class probabilities", colnames(predict(t3, type = "prob")[[1]]))

# Bug 5: PCA with observations in columns (cmode = 2), predicting the training data
M <- d$Cmat %*% matrix(rnorm(2 * n), 2) + matrix(rnorm(n * n), n)
tp <- tunecpfa(t(M), y, model = "pca", nfac = 2, cmode = 2, method = "PLR", nfolds = 5,
               family = "binomial", parameters = pars, verbose = FALSE)
w <- function(...) predict(tp, type = "classify.weights", ...)[[1]]
show("5. largest difference, should be 0", round(max(abs(w(newdata = t(M)) - w())), 2))

# Bug 6: cpm() with a factor and a numeric vector
r <- cpm(factor(c(0, 1, 1)), c(0, 1, 1))
show("6. size of confusion matrix, then TPR", c(dim(r$cm), r$class.eval$tpr))

# Bug 7: plots for PCA on an 8 x 8 x 60 array (64 variables, 60 observations)
o <- cpfa(X, y, model = "pca", nfac = 2, nrep = 2, nfolds = 5, method = "PLR",
          family = "binomial", parameters = pars, verbose = FALSE)
show("7. size of plotted loadings, cmode = 2", dim(plotcpfa(o, cmode = 2)$Aweights))

# Bug 8: two folds and user-supplied lambda values, in either order
lam <- function(l) {
  pars$lambda <<- l
  run(y, "PLR", family = "binomial", nfolds = 2)$opt.param$lambda
}
show("8. selected lambda, given 3, 0.1, 0.01", lam(c(3, .1, .01)))
show("8. selected lambda, given 0.01, 0.1, 3", lam(c(.01, .1, 3)))

# Bug 9: cpm() with a label that is not in 'level'
show("9. accuracy with a label left out of 'level'",
     cpm(c(0, 1, 2, 2), c(0, 1, 1, 1), level = c(0, 1))$class.eval$acc)
```

| Line | 1.3.3 | 1.4.0 |
|---|---|---|
| 1. accuracy (PLR, SVM), levels 0, 1 | 0.88, 0.88 | 0.88, 0.88 |
| 1. accuracy (PLR, SVM), levels 1, 0 | 0.88, 0.12 | error |
| 2. CV error for NN, 10 folds | 0.2 | 0.2 |
| 2. CV error for NN, leave-one-out | 0.47 | 0.18 |
| 2. CV error for SVM, leave-one-out | error | 0.18 |
| 3. rows of importance results | error | 22 |
| 4. columns of class probabilities | 1, 2, 0 | 0, 1, 2 |
| 5. largest difference, should be 0 | 2.59 | 0 |
| 6. size of confusion matrix, then TPR | 3, 3, NaN | 2, 2, 1 |
| 7. size of plotted loadings, cmode = 2 | 60, 2 | 64, 2 |
| 8. selected lambda, given 3, 0.1, 0.01 | 0.01 | 0.01 |
| 8. selected lambda, given 0.01, 0.1, 3 | 3 | 0.01 |
| 9. accuracy with a label left out of 'level' | 1 | error |
