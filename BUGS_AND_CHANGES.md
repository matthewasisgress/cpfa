# cpfa 1.4.0: bugs fixed and changes made

This document compares **cpfa** 1.3.3 with the modified source in this
folder, which is now numbered 1.4.0. It covers every bug found, every
change made, and how each was checked. A shorter version is in
`ChangeLog`.

## Summary

- **Bugs:** 98 problems were found, and all are fixed. Thirty-two of
  them gave wrong results without any error or warning (section 1).
  Twenty-three stopped with an error on valid input (section 2).
  Forty-three are missing input checks, clean-up after errors, needless
  computing time, or mistakes in the help files and vignette (section
  3).
- **Most serious:** Bugs 32 to 34 were found while the unit tests were
  written. They affect Parafac and Parafac2 models with constraints and
  can lower accuracy to the level of guessing. If you have published or
  saved results from models with constraints, read these three first.
- **SVM and PLR for classification:** SVM now follows `prior`, like PLR,
  NN, and GBM (bug 42). PLR now gives better probabilities, and its
  cross-validation error can be compared with those of the other methods
  (bugs 44 and 45). These corrections change existing results (section
  7).
- **Regression:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  and its related functions now accept `family = "gaussian"` for a
  numeric response (section 4). RDA is the only one of the six methods
  that cannot do this, because it needs class labels.
- **Probability measures and ensembles:**
  [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md)
  and
  [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md)
  calculate measures from class probabilities, such as the area under
  the ROC curve.
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  combines methods into an ensemble, for classification and for
  regression (section 5). For classification, RF and RDA are left out
  because they ignore `prior`. All other functions still use the
  threshold measures.
- **Methods with different cost settings:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  and
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md)
  now give a warning when RF or RDA is used together with other methods
  for classification (section 5).
- **Arrays from text:** `autocpfa()` and its related functions were
  developed in this folder. Since December 29, 2026, they are a separate
  package, **autocpfa**, which uses **cpfa** (section 6).
- **Unit tests:** The package now has 297 tests that cover every
  function (section 8).
- **Existing results:** For classification input that already worked,
  results from RF, NN, RDA, and GBM are unchanged except where section 7
  says otherwise. The most common exception: if SVM is used in the same
  call, later results are based on other random numbers than before, so
  they differ as they would with another seed (bug 74). Results from PLR
  change in most cases, and results from SVM change when the classes
  have different weights. All differences come from bugs in this
  document (section 8).
- **Existing code:** Some input that used to be accepted now gives an
  error or a warning (section 7).
- **Later reviews:** The first version of 1.4.0 (commit `060a0b6`) had
  seven mistakes of its own. They are fixed and listed in section 8.
  Bugs 29 to 31 were added in the second review, bugs 32 to 41 in the
  third, bugs 42 to 47 in the fifth, bug 48 in the seventh, bugs 49 to
  63 in the eighth, bugs 64 to 76 in the twelfth, bugs 77 to 82 in the
  thirteenth, bug 83 in the fourteenth, bugs 84 to 88 in the fifteenth,
  bugs 89 to 96 in the sixteenth, and bugs 97 and 98 in the seventeenth.
  The fourth review looked for patterns that fail CRAN checks in the
  changes themselves, and for tests that only repeat the package’s own
  code (section 8). The sixth review was yours. It covered the five new
  functions for performance measures and ensembles, and its findings are
  fixed as well. The seventh, ninth, and eleventh reviews were mostly
  about `autocpfa()`, which is now a separate package. The eighth was
  your audit of 20 R files, eight help files, and the vignette. The
  tenth was your audit of `NAMESPACE`, `DESCRIPTION`, and `ChangeLog`.
  The twelfth was your second audit of the functions and help files. The
  thirteenth went through all files of the package once more. The
  fourteenth was your audit of the whole package folder. After that,
  `autocpfa()` was moved to its own package (section 6). The fifteenth
  was another search for bugs in all R files. The sixteenth was your
  third audit of the functions. The seventeenth was about new data that
  contain only zeros. Everything that needed a fix is fixed (section 8).

## 1. Bugs that gave wrong results without a warning

The appendix has a short script that shows most of these in 1.3.3. It
leaves out bug 35, which is too rare for a short example, and bugs 44,
46, 49, 50, 65, and 86, which would need a longer one or call internal
functions.

**1. Factor levels that are not in increasing order**
([`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md))

- *Problem:* The check on `y` sorted the levels before comparing them,
  so any order passed. SVM, RF, and NN then disagreed with the rest of
  the code about which class was which.
- *Example with two classes:* With levels `c("1", "0")` and otherwise
  identical data, test accuracy fell from .90 to .10 for SVM, from .80
  to .18 for RF, and from .88 to .13 for NN.
- *Example with 11 classes:* `factor(as.character(labels))` sorts the
  levels as 0, 1, 10, 2, and so on. SVM accuracy fell from .98 to .18.
- *Fix:* An error now explains how to reorder the levels
  (`R/famcheck.R`).

**2. Cross-validation folds with one observation** (all methods except
PLR)

- *Problem:* This occurs with leave-one-out cross-validation, or
  whenever `nfolds` is more than half the number of observations. R
  turned the one-row matrix into a column, so predictions used the wrong
  data.
- *Example:* The leave-one-out error was .56 for NN and .50 for GBM.
  Calculated by hand, it is .17 and .21. SVM, RF, and RDA stopped with
  an error.
- *Fix:* All six methods now work (`R/kcv.*.R`). NN gives .17. GBM gives
  .25, where the remaining difference from .21 is one observation and
  comes from random subsampling.

**3. Permutation importance when a test split lacks a class**
([`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md))

- *Problem:*
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
  did not tell
  [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
  which classes exist. If only two of three classes appeared in a test
  split, the binary formulas were used.
- *Example:* The true positive rate was 1 when it is undefined, and the
  false positive rate was .33 instead of .11. If the split and the
  predictions shared a single class, the function stopped with an error.
- *Fix:* All class levels are now used (`R/pficpfa.R`). Measures that
  are undefined for a split are now counted as missing, so `nvalid` can
  be lower than before.

**4. Column order of SVM class probabilities**
([`predict()`](https://rdrr.io/r/stats/predict.html) with
`type = "prob"` and three or more classes)

- *Problem:* Columns followed the order in which the classes first
  appear in the training data (e.g., 0, 2, 1), because **e1071** stores
  them that way. Columns for the other methods are always in the order
  0, 1, 2.
- *Example:* Choosing the class with the highest probability gave an
  accuracy of .38, while `type = "response"` gave .73.
- *Fix:* Columns are now in class order, so both give the same labels
  (`R/svmhelper.R`). Results from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  were not affected.

**5. New data for PCA with observations in columns**
([`predict()`](https://rdrr.io/r/stats/predict.html) after
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
with `cmode = 2`)

- *Problem:* `newdata` was not transposed. This gave an error when the
  dimensions differed and wrong predictions when they matched.
- *Example:* With a square matrix, component scores differed from the
  correct values by up to 2.25.
- *Fix:* `newdata` is now transposed, and the difference is 0
  (`R/predict.tunecpfa.R`). Results from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  were not affected.

**6. [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
with one factor and one numeric vector**

- *Problem:* The help file allows this, but factor codes start at 1 and
  the numeric labels start at 0. A two-class problem became a
  three-class table. Results were only correct when `level` was supplied
  or when the labels were 1, 2, and so on.
- *Example:* The true positive rate was NaN instead of .75, and the
  false positive rate was .17 instead of .25.
- *Fix:* Factor levels that are numbers are now matched to the numeric
  labels. If the levels are not numbers, or if they do not match numeric
  labels that start at 0, the factor is converted to codes that start at
  0, as the help file describes (`R/cpm.R`, `R/labmatch.R`).

**7. Plots for PCA on three-way and four-way arrays**
([`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md)
with `cmode = 2`)

- *Problem:* The array had already been unfolded with observations in
  rows, but it was transposed again. The plot showed scores for the 60
  observations instead of loadings for the 42 variables.
- *Fix:* `cmode` is now ignored in this case (`R/plotcpfa.R`).

**8. Two-fold cross-validation with your own `lambda` values** (PLR with
`nfolds = 2`)

- *Problem:* **glmnet** sorts `lambda` from largest to smallest, but
  errors were matched to the values in the order they were supplied.
- *Example:* Supplying the same values in increasing order selected 3.00
  instead of 0.01, and training accuracy fell from .88 to .50.
- *Fix:* The order no longer matters (`R/kcv.plr.R`). Three or more
  folds were not affected.

**9. [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
dropped labels that are missing from `level`**

- *Problem:* Observations with those labels were removed without a
  warning.
- *Example:* Two of six observations were misclassified and had labels
  outside of `level`. The function reported an error of 0 and an
  accuracy of 1.
- *Fix:* This is now an error (`R/cpm.R`).

**32. Component models that ended abnormally because of constraints**
([`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
[`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md))

- *Problem:* A constraint can force all weights of a component to zero.
  [`parafac()`](https://rdrr.io/pkg/multiway/man/parafac.html) and
  [`parafac2()`](https://rdrr.io/pkg/multiway/man/parafac2.html) then
  stop early and return a convergence flag of 2. **cpfa** never looked
  at this flag. In 1,274 of 1,275 such Parafac fits, the model had
  stopped before the weights of the observations were estimated, so the
  features were still random starting values.

- *When it happens:* Mostly when there are more components than the data
  support and `nstart` is small. The table shows how often the selected
  Parafac solution was affected in simulations with two true components
  and a non-negative constraint on every mode.

  | Data                  | `nstart` | 1 component | 2   | 3   | 4   | 5   |
  |-----------------------|----------|-------------|-----|-----|-----|-----|
  | Non-negative          | 10       | 0%          | 0%  | 0%  | 5%  | 23% |
  | Non-negative          | 2        | 0%          | 1%  | 11% | 41% | 64% |
  | Positive and negative | 10       | 0%          | 0%  | 11% | 59% | 92% |

  When only the last mode was constrained to be non-negative, it did not
  happen with `nstart` of 2 or more (3,705 fits). With `nstart = 1`, it
  happened in 1 to 2 percent of fits with three or four components. With
  Parafac2, it was seen only with non-negative orthogonal weights in a
  mode other than the last.

- *Example:* Accuracy was about .50 for affected fits and .76 for other
  fits. Features for new data could be as large as 10^17. With some
  constraints, all weights were exactly zero, and the run stopped with
  `x has missing values; consider using makeX()`.

- *Fix:* There is now a warning that suggests fewer components,
  different constraints, or a larger `nstart`. The flag is stored in the
  new output `cflag`. A feature without any variance is set to 0 instead
  of being divided by a standard deviation near zero (`R/flagcheck.R`,
  `R/scalehelper.R`). The affected fits are still returned and still
  count in the averages from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  so please check `cflag`.

**33. Constraints on the classification mode were applied to new data**
([`predict()`](https://rdrr.io/r/stats/predict.html),
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md))

- *Problem:* A constraint such as `"orthog"` on the classification mode
  describes all observations together.
  [`predict()`](https://rdrr.io/r/stats/predict.html) applied it to the
  new observations as a group. Their weights were on the wrong scale and
  depended on which observations were predicted together.
- *Example:* Weights of the same observation were (.21, .10) when it was
  predicted with 14 others and (.65, -.05) with 2 others. In a
  simulation, test accuracy from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  was .73 and is now .83.
- *Fix:* Only a non-negative constraint is applied to new data, because
  it describes each observation separately. Weights in the example are
  now (.54, .30) in both cases (`R/predict.tunecpfa.R`,
  `R/nonnegcheck.R`).
- *Not affected:* Models whose classification mode is unconstrained or
  non-negative. This includes all of the package’s examples.

**34. Parafac2 predictions for one or a few new observations**
([`predict()`](https://rdrr.io/r/stats/predict.html),
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
with very small test sets)

- *Problem:* When a component was zero for every new observation,
  [`parafac2()`](https://rdrr.io/pkg/multiway/man/parafac2.html) stopped
  after one step (the same flag as in bug 32). This is likely when only
  one observation is predicted. In simulations with a non-negative
  constraint, it happened in 8 to 10 percent of such predictions.
- *Example:* About 40 percent of these stopped predictions were off by
  more than half a standard deviation, and some by more than three.
- *Fix:* In this case, the new observations are now estimated together
  with the original data (`R/predict.tunecpfa.R`). Of 129 predictions
  that used to stop early, one is still off, for a different reason (see
  section 9, “Parafac2 predictions”).

**35. Stored test weights for Parafac2**
([`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md))

- *Problem:* For each split,
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  estimated the weights of the test set twice, with different random
  starts. One set was used for the predictions, and the other was stored
  in `predweights`. They were almost always the same, but not always: 6
  of 102,531 performance values did not follow from the stored weights.
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
  uses the stored weights.
- *Fix:* The weights are now estimated once, stored, and used for all
  predictions (`R/cpfa.R`). None of 98,472 values differ now.

**36. Parallel runs could not be repeated**
([`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
with `parallel = TRUE`)

- *Problem:* Random numbers for the workers were set once, before the
  first component model. With two or more values of `nfac`, later models
  started from whatever random numbers the workers had left, which
  depends on how work was divided between them.
- *Example:* Six runs with the same seed, `nfac = 1:4`, and methods PLR
  and RF did not agree. For two components, only the order and signs of
  the components changed. For three and four components, the components
  themselves and the cross-validation errors changed as well.
- *Fix:* Random numbers are now set for each component model
  (`R/tunecpfa.R`). Results are the same for the same seed and the same
  number of workers.

**42. SVM labels and probabilities hardly followed `prior`** (all
functions that use SVM for classification)

- *Problem:* SVM used `prior` when a model was fit. Package **e1071**
  then scales the class probabilities to the class proportions in the
  training data, which cancels most of the effect. **cpfa** takes class
  labels from these probabilities, so SVM found fewer cases of a rare
  class than PLR, NN, and GBM.
- *Example with two classes:* With 20 percent positive cases, the true
  positive rate was .66 and the true negative rate was .94. With equally
  important classes, the best possible values are .83 and .83. SVM now
  reaches .83 and .84.
- *Example with three classes:* When 10 percent of the observations
  belonged to the rarest class, SVM found 54 percent of them. It now
  finds 84 percent, and PLR, NN, and GBM find 82 to 84 percent.
- *Fix:* The probabilities are multiplied by the class weights and
  rescaled to sum to 1 (`R/svmhelper.R`). Labels are still taken from
  the probabilities.
- *What to expect:* For unequal classes, plain accuracy can be lower
  than before, because the rare class now counts as much as the others.
  In 162 simulated data sets, plain accuracy went from .82 to .73, but
  accuracy averaged over the classes went from .69 to .74.
- *Not affected:* SVM with equal class weights. This is the case for
  classes of equal size without `prior`, and for equal values in
  `prior`.

**43. SVM labels that contradicted the SVM model** (all functions that
use SVM for classification)

- *Problem:* **e1071** estimates class probabilities with a small
  cross-validation of its own. When a model separates the classes
  weakly, these probabilities can run in the wrong direction, so that
  the class chosen by the model gets the lower probability. **cpfa**
  selected `gamma` and `cost` with the labels of the model, but it took
  the final labels from the probabilities. The cross-validation error
  could look good while the final labels were reversed.
- *When it happens:* Mostly in small samples and with your own `foldid`,
  when every fold has the same class proportions. In simulations of this
  case, accuracy was at least .15 lower than it should be in 48 of 360
  fits. With the default folds, this happened in 1 of 360 fits.
- *Example:* The cross-validation error was .22, but 82 percent of the
  labels were wrong. The values are now .27 and 20 percent.
- *Fix:* The probabilities of the best setting are compared with the
  labels of the model. If they contradict each other, the setting with
  the next lowest error is used (`R/svmcheck.R`, `R/kcv.svm.R`). None of
  the 720 fits above has reversed labels now.
- *Other corrections that were tested:* Selecting `gamma` and `cost`
  with the labels from the probabilities lowered accuracy for equal
  classes from .777 to .752. Fitting the best setting again, with new
  random numbers, was no better than using the next setting.

**44. PLR cross-validation error was weighted by class** (PLR for
classification with three or more folds)

- *Problem:* The error in `kcv.error` was weighted by class for PLR,
  while the other methods report a plain error rate. PLR could not be
  compared with them when classes differ in size.
- *Example:* PLR reported .243, and its plain error rate was .260.
- *Fix:* PLR now reports the plain error rate, averaged over the folds
  (`R/kcv.plr.R`).

**45. PLR probabilities were too close to .5** (PLR for classification)

- *Problem:* `alpha` and `lambda` were selected by classification error.
  This often favors a strong penalty, which hardly affects the labels
  but moves the probabilities toward .5.
- *Example:* In 370 simulated data sets, the average Brier score was
  .347. It is now .295, and the best possible value is .278. Accuracy
  averaged over the classes hardly changed (.783 and .785).
- *Fix:* `alpha` and `lambda` are now selected by deviance, which
  measures the quality of the probabilities and is also the default in
  **glmnet** (`R/kcv.plr.R`). The error in `kcv.error` is still a
  classification error, but for the selected model. It is a little
  higher than before (.226 instead of .208) because the model with the
  lowest error is no longer picked. It is also closer to the error for
  new data (.219).

**46. PLR coefficients with two folds and your own `lambda` values**
(PLR with `nfolds = 2`)

- *Problem:* The final model was fit with the `lambda` values of
  **glmnet**, so its coefficients at your value were interpolated.
- *Example:* A coefficient was .4998 instead of .4995.
- *Fix:* The final model is fit with your values (`R/kcv.plr.R`).

**49. Importance was lost when a measure was undefined after one
shuffle**
([`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md))

- *Problem:* Some measures are undefined for some predictions. Precision
  (`ppv`), for example, is undefined if no observation is classified as
  positive. If this happened after only one of the shuffles of a
  feature, importance for this measure was lost for the whole split.
  This mostly affects small test sets and rare classes. It happens most
  often for features that matter, so the mean over the other splits is
  misleading.
- *Example:* With 15 percent positive cases, eight test observations,
  and 20 splits, the importance of the first component for precision is
  .60, based on all 20 splits. Without the fix, it is .42, based on only
  8 of them. In 1.3.3, it was .43, based on 12.
- *How to notice it in old results:* `nvalid` is lower than `n`.
- *Fix:* Only the shuffles for which the measure is undefined are left
  out (`R/pficpfa.R`).

**50. Class labels in direct calls to the cross-validation functions**
([`kcv.plr()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md),
[`kcv.svm()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md),
[`kcv.rf()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md),
[`kcv.nn()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md),
and
[`kcv.gbm()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md))

- *Problem:* These functions only worked if `y` was a factor with levels
  0, 1, 2, and so on. With other input, some stopped with an unclear
  error, and others returned a wrong cross-validation error.
- *Example:* For the same data, the error of SVM was .17 for a factor
  and 1.00 for the numbers 0 and 1. It was the same for RF, with a
  warning from **randomForest** that did not explain the cause. NN
  stopped with `subscript out of bounds`. All three now give the same
  error for both.
- *Not affected:*
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  which always use the right kind of factor. These functions are
  internal, so you will only have seen this if you called them yourself.
- *Fix:* Class labels are converted first. For
  [`kcv.plr()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md),
  the default weights are now the same for any number of folds, and the
  constant column that is added to a single feature is in the same place
  as in
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md).

**64. Simulated labels in which a class is missing**
([`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)
with three or more classes)

- *Problem:* In small data sets, or with a rare class, the simulated
  labels could leave out a class. There was no warning.
- *Example:* With 12 observations, three classes, and
  `props = c(.8, .1, .1)`, a class was missing in 51 of 200 data sets.
  If the last class is missing, the data look like data with two
  classes. If another class is missing,
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  stop with an error about the labels.
- *Fix:* Simulated labels without all classes are not used
  (`R/simcpfa.R`). Now all 200 data sets have three classes. With
  `smethod = "eigende"`, the size of each class follows from `props`. If
  `props` is too small for a class, an error says so.

**65. Offset with two folds**
([`kcv.plr()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md)
with `nfolds = 2`)

- *Problem:* Input `offset` was ignored. With three or more folds, it
  was used.
- *Not affected:*
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  which do not use an offset. You will only have seen this if you called
  this internal function yourself.
- *Fix:* It is used for any number of folds (`R/kcv.plr.R`).

**77. Averages over classes when a class has a weight of 0**
([`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
with three or more classes)

- *Problem:* A class with a weight of 0 in `prior` should not count in
  averages over classes. If this class also had no observations, or was
  never predicted, the averages were `NaN`.
- *Example:* The known labels are 0, 0, 1, 1, and the predicted labels
  are 0, 1, 1, 1. A third class has no observations, and `prior` is
  `c(.5, .5, 0)`. The mean true positive rate is .75, but 1.3.3 returned
  `NaN`.
- *Not affected:*
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  which does not use such weights.
- *Fix:* Classes with a weight of 0 are left out (`R/cpm.R`).

**78. New data with columns in another order**
([`predict()`](https://rdrr.io/r/stats/predict.html) with PCA, and
`newdata.z` for all models)

- *Problem:* Columns of new data were used by position, even if their
  names showed another order than in the original data. There was no
  warning.
- *Example:* In 40 simulated data sets with six variables, the accuracy
  for new observations was .69 with columns in the original order. With
  the same columns in reverse order, it was .50, which is the level of
  guessing. Now it is .69 for both.
- *Not affected:* Predictions for new data with the same order of
  columns, and all results from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md).
- *Fix:* Columns are matched by name if they have the same names as in
  the original data, and by position otherwise (`R/predict.tunecpfa.R`).

**82. Very large class scores** (RDA, and PLR with three or more
classes)

- *Problem:* Both methods calculate a score for each class and turn the
  scores into probabilities with
  [`exp()`](https://rdrr.io/r/base/Log.html). For a score above about
  709, R returns infinity for
  [`exp()`](https://rdrr.io/r/base/Log.html), and the probability is
  `NaN`. [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  then ignored the class with the largest score and chose another one,
  or returned a missing label, without a warning. In some cases,
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  stopped with an unclear error, such as `replacement has length zero`.
  The reason is how the packages **rda** and **glmnet** calculate these
  probabilities.
- *When it happens:* For observations with extreme values. In random
  data sets, 42 of 191 were affected if one or two observations were 10
  to 1,000 times as large as usual, and none of the other 288 were. With
  values of `rda.alpha` close to 1, it can also happen for ordinary
  observations if classes are very far apart.
- *Example:* With three classes and a new observation far out on the
  side of class 2, both methods predicted class 0. With three classes
  that are 100 standard deviations apart and `rda.alpha = .999`, the
  accuracy of RDA in the test sets was .78. Now it is 1.
- *Not affected:* Cross-validation errors, selected settings, and the
  other four methods.
- *Fix:* The largest score is subtracted first, which does not change
  the probabilities (`R/scorehelper.R`). This is only done for scores
  that [`exp()`](https://rdrr.io/r/base/Log.html) cannot handle, so all
  other results stay the same to the last digit.

**84. A missing class label in simulated data**
([`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)
with `smethod = "eigende"`)

- *Problem:* The function creates a continuous variable and cuts it into
  classes at the cumulative sums of `props`. In R, `.7 + .2 + .1` is
  slightly less than 1. The last cut was then just below the largest
  value, so this observation got the label `NA`. There was no warning.
- *Example:* With `props = c(.7, .2, .1)`, `c(.2, .7, .1)`, or
  `c(.6, .3, .1)`, one label was missing in all 12 data sets that I
  tried. With 100 observations and the default `props`, the same
  happened for 6, 7, and 10 classes.
- *Related error:* If the sum was slightly more than 1, for example
  because `props` was rounded to nine digits, the function stopped with
  `'probs' outside [0,1]`.
- *Not affected:* Proportions such as `c(.5, .3, .2)`, whose sum is
  exactly 1, and the default method `"logistic"`.
- *Fix:* The last cut is always at the largest value (`R/simcpfa.R`).

**85. F-score without true positives**
([`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md),
and averages from
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
[`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md),
and
[`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md))

- *Problem:* If all cases that are classified as positive are wrong,
  precision and recall are both 0, and so is the F-score. The formula
  divides 0 by 0 in this case, so
  [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
  returned `NaN`. Averages leave out undefined values. The worst test
  sets therefore did not count, and the average F-score was too high.
- *Example:* In 4,000 simulated test sets with 3 positive cases among
  12, the F-score was undefined in 21 percent. The average was .48. Now
  it is .39.
- *Not affected:* All other measures. If no case is classified as
  positive, precision is not defined, and the F-score is still `NaN`, as
  the help file says.
- *Fix:* The F-score is 0 if precision and recall are both 0
  (`R/cpm.R`).

**86. Means and standard deviations after alignment**
([`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
with `align = TRUE`)

- *Problem:* Component weights are standardized. Their original means
  and standard deviations are stored with them, as the attributes
  `scaled:center` and `scaled:scale`. When alignment changed the order
  of the components, these attributes kept the old order. Anyone who
  used them to get the original weights back got wrong values.
- *Example:* In one replication with three components in the order 3, 2,
  1, the stored standard deviations were 7.33, 2.02, and 1.46 instead of
  1.46, 2.02, and 7.33. In a test, this was wrong for all 18 sets of
  weights whose order had changed.
- *Not affected:* The weights themselves, predictions, performance
  measures, importance, and plots.
- *Fix:* The attributes follow the new order (`R/cutback.R`,
  `R/postalign.R`).

**87. One training observation too many**
([`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md))

- *Problem:* The size of the training set is the number of observations
  times `ratio`, rounded up. In R, `100 * .55` is slightly more than 55
  and was rounded up to 56.
- *When it happens:* Rarely. With `ratio = .55`, it affected 25 of the
  996 sample sizes from 5 to 1,000. With the default of .8, and with .5,
  .6, .65, .7, .75, .85, .9, and .95, it affected none. It is more
  common for ratios from [`seq()`](https://rdrr.io/r/base/seq.html),
  which contain rounding error themselves.
- *Fix:* Rounding error is removed before rounding up (`R/cpfa.R`).

**89. Order of `subsample` and `nrounds`**
([`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
and
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
with GBM)

- *Problem:* The values of all other tuning parameters are sorted, so it
  does not matter in which order you supply them. These two were used in
  the order given. If several settings have the same cross-validation
  error, the first one is selected, so the order decided which one that
  was. GBM also draws random observations for each setting. Results
  could therefore differ even without ties.
- *Example:* With `subsample = c(.6, 1)` and `nrounds = c(1, 2)`, GBM
  selected 1 and 1. With the same values in reverse order, it selected
  .6 and 2.
- *Not affected:* The default values, and values in increasing order.
- *Fix:* Both are sorted (`R/tunecpfa.R`).

**90. New data for PCA with other modes than the original data**
([`predict()`](https://rdrr.io/r/stats/predict.html) after
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md))

- *Problem:* For PCA,
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  turns a three-way or four-way array into a matrix.
  [`predict()`](https://rdrr.io/r/stats/predict.html) does the same with
  new data, but it only checked whether the number of variables was the
  same. It therefore accepted a matrix instead of an array, an array
  instead of a matrix, and arrays with exchanged modes. Unless the
  values happened to be in the right order, they were assigned to the
  wrong variables.
- *Example:* For a 6 x 4 x 60 array, accuracy fell from .87 to .58 when
  the first two modes of the same data were exchanged.
- *Not affected:* Results from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  and new data with the same modes as the original data.
- *Fix:*
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  stores the original dimensions in a new element, `origdim`.
  [`predict()`](https://rdrr.io/r/stats/predict.html) compares them with
  the new data and gives an error if they differ (`R/tunecpfa.R`,
  `R/predict.tunecpfa.R`). Output that was saved with an earlier version
  does not contain them, so there is no such check for it.

## 2. Bugs that stopped with an error on valid input

All of these now work.

| \# | Input | Error in 1.3.3 | File |
|----|----|----|----|
| 10 | Column names on `z`, with RF | `subscript out of bounds` | `tunecpfa.R`, `predict.tunecpfa.R` |
| 11 | [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) with `family` left out or abbreviated (e.g., `"bin"`), then [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md) | `the condition has length > 1`, or `Input 'x' cannot contain missing values` | `cpfa.R`, `pficpfa.R` |
| 12 | A test split with one observation | Varied by model, e.g., `Input 'newdata' cannot be of class 'matrix'` | `cpfa.R`, `predict.tunecpfa.R` |
| 13 | `foldid` in [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) when `cmode` is not the last mode | `Input 'foldid' must match number of levels in classification mode` | `tunecpfa.R` |
| 14 | Your own cluster in `cl`, without **multiway** loaded on its workers | `object 'parafac_3way' of mode 'function' was not found` | `tunecpfa.R`, `plotcpfa.R` |
| 15 | Factor columns in [`cpm.all()`](https://matthewasisgress.github.io/cpfa/reference/cpm.all.md) | `Input 'y' must be of class 'numeric', 'factor', or 'integer'` | `cpm.all.R` |
| 16 | [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md) on output made with `type.out = "measures"` | `all values are 'NA'` | `plotcpfa.R` |
| 17 | `simcpfa(nclass = NULL)`, which should default to 2 | `missing value where TRUE/FALSE needed` | `simcpfa.R` |
| 18 | Repeated values in `method` or `nfac` | `length of 'dimnames' [1] not equal to array extent` | `cpfa.R`, `tunecpfa.R` |
| 29 | `plot.out = TRUE` with a measure that is undefined in every split (e.g., `"tpr"` when no test set contains class 1) | `invalid first argument`, after all models had been fit | `cpfa.R` |
| 37 | The internal functions [`kcv.plr()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md), [`kcv.svm()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md), [`kcv.rf()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md), [`kcv.nn()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md), [`kcv.rda()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md), and [`kcv.gbm()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md) with their default arguments | Varied by function, e.g., `invalid 'times' argument` | `kcv.*.R`, `kcvcheck.R` |
| 40 | An array in which a mode has only one level: in [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) with Parafac, and in [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md), [`predict()`](https://rdrr.io/r/stats/predict.html), and [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) with Parafac2. For Parafac2, the same data worked as a list, but not with `align = TRUE` | Varied, e.g., `Input 'x' cannot be of class 'matrix' if model is 'parafac' or 'parafac2'` | `cpfa.R`, `tunecpfa.R`, `predict.tunecpfa.R`, `alignmod.R` |
| 47 | PLR with two folds, when one fold cannot be fit for each value of `lambda`. This was only seen with three classes, mostly with very small values of `lambda` | `subscript out of bounds` | `kcv.plr.R` |
| 51 | [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md) with `smethod = "eigende"`, your own weights for the classification mode, and only zeros in `corresp` | `missing values and NaN's not allowed if 'na.rm' is FALSE` | `simcpfa.R` |
| 52 | [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) with `align = TRUE`, when all weights of a component are 0 in one mode | `missing value where TRUE/FALSE needed` | `postalign.R`, `alignmod.R` |
| 53 | [`predict()`](https://rdrr.io/r/stats/predict.html) for Parafac2, when rounding error makes an eigenvalue of `Phi` slightly negative | `infinite or missing values in 'x'` | `predict.tunecpfa.R` |
| 54 | Direct calls to the six `kcv` functions with `parallel = NULL`, or with `nfolds = NULL` and fewer than ten observations or your own folds, and to [`kcv.rf()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md) with `xtest` | Varied, e.g., `argument is of length zero` | `kcv.*.R`, `kcvcheck.R` |
| 66 | `foldid` with ordinary numbers, such as `rep(c(1, 2, 3), 20)`, in [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) or in the list for [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md). Only class integer was accepted, such as `rep(1:3, 20)` | `Input 'foldid' must be of class integer` | `tunecpfa.R` |
| 79 | An ordered factor for `y`, with SVM or RF. The other four methods worked | `comparison of these types is not implemented` | `tunecpfa.R`, `cpfa.R` |
| 81 | A rare class in [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) or [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md). By chance, random folds could leave out too many of its observations to fit PLR, RF, RDA, or SVM. With three or more classes, SVM stopped only if a single class was left. With 4 of 60 observations in the smaller class and ten replications, [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) stopped in 6 of 6 calls for PLR, and in 3 of 6 calls for each of the others | Varied, e.g., `one multinomial or binomial class has 1 or 0 observations; not allowed` | `foldhelper.R`, `tunecpfa.R` |
| 83 | `parallel = TRUE` on a computer where R cannot tell the number of cores, so that [`detectCores()`](https://rdrr.io/r/parallel/detectCores.html) returns `NA` | `numeric 'names' must be >= 1` | `cpfa.R`, `tunecpfa.R`, `plotcpfa.R`, `pficpfa.R` |
| 88 | [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md) with `type = "conditional"` and ridge regression (the default) if a feature had very large values. For a feature from `z` with `compscale = FALSE`, this was the case at about 100 million. It also happened for some models that had ended abnormally (bug 32) | `system is computationally singular` | `pficpfa.R` |
| 97 | New data with only zeros in [`predict()`](https://rdrr.io/r/stats/predict.html), for Parafac and Parafac2. An observation with only zeros worked together with others, but not alone. The same was true for values that are extremely close to zero. [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) stopped if a test split contained only such observations | `object 'ssenew' not found` | `predict.tunecpfa.R` |

For bug 29, that box plot is now skipped with a warning, and the results
are returned. For bug 81, the observations of each class are now spread
across the folds, but only if the first random folds cannot be used. In
all other cases, a seed gives the same folds as before. If no folds can
be used, for example because a class has only one observation, a clear
error says so. For bug 97, the functions in **multiway** do not start
when the data contain only zeros. Such observations are now fit together
with the training data. This gives the same weights as fitting them
together with other new data.

## 3. Input checks, clean-up, and help files

| \# | Problem in 1.3.3 | Now |
|----|----|----|
| 19 | A misplaced parenthesis, `any(as.numeric(prior)) < 0`, meant negative and zero priors were not caught. `prior = c(0, 1)` ran with an infinite weight. | Error: priors must be positive |
| 20 | `foldid` values other than 1 through `nfolds` (e.g., 0, 1, 2) gave unclear errors for all six methods. | Clear error |
| 21 | A `ratio` that left no test observations gave an unclear error. | Clear error |
| 22 | After an error in a parallel run, worker processes kept running (seven in the test). After any parallel run that did not use your own `cl`, your own `%dopar%` code failed with `invalid connection`. | Workers are always stopped, and `%dopar%` works afterwards |
| 23 | PCA with too many components gave `subscript out of bounds`. | Clear error that states the limit |
| 24 | The help files allowed `size = 0` for NN, but it always failed with `no weights to fit`. | `size` must be 1 or greater, in both the code and the help files |
| 25 | The help file for [`predict()`](https://rdrr.io/r/stats/predict.html) said that the default `threshold` comes from class proportions. The code uses 0.5. | Help file corrected, code unchanged |
| 26 | Multiclass GBM relied on **xgboost** returning a matrix. Version 3.2.1.1, used here, does. The [documentation for 1.7](https://www.rdocumentation.org/packages/xgboost/versions/1.7.11.1/topics/predict.xgb.Booster) describes a vector. That version was not available, so the tests imitate its output. | Both forms are handled |
| 27 | A class with no observations in a training split gave unclear errors for PLR, SVM, RF, and RDA, and also for GBM unless it was the last class. | Clear error that suggests `stratify = TRUE` for PLR, SVM, RF, and RDA. GBM now works for any missing class, as NN already did |
| 28 | [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md) on output made with `light = TRUE` gave `invalid first argument, must be an array`. | Clear error that names `light` as the cause |
| 30 | The usage line of [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) listed `"measures"` first for `type.out`, which in R normally means that it is the default. The argument description and the code both use `"descriptives"`. | `"descriptives"` is listed first. The default is the same as before |
| 31 | Some statements in the vignette did not match its results. For example, the text of Example 2 named RF with two components as the most accurate (.77), but PLR with three components was (.83). The reference for **doParallel** was listed twice, under “Corporation, M.” and under “Microsoft Corporation”. | Wording corrected in Examples 1 to 3 and in the conclusion. The first of the two references is removed. The code of Examples 1 and 3 is unchanged. Example 2 now uses GBM instead of RF, for a different reason (section 5) |
| 38 | The help file for [`cpm.all()`](https://matthewasisgress.github.io/cpfa/reference/cpm.all.md) said that each set of labels in `x` is evaluated against the predicted labels in `y`. In the code, `x` contains the predicted labels and `y` the known labels. | Help file corrected, code unchanged |
| 39 | Some invalid input gave unclear errors, or an error only at the end of a run: two values for `model`, one invalid value in `type.out`, more than one `threshold`, text for a tuning parameter or for `nshuffles`, and `NA` for arguments that must be `TRUE` or `FALSE`. | Clear errors at the start |
| 41 | [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md) with a binomial distribution accepted a `size` that is a whole number except for rounding error, such as `0.1 * 3 * 10`. All simulated values were then missing, and the only hint was the warning `NAs produced`. | The value is rounded, and the data are complete |
| 48 | [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) accepted a missing value in `level`. It also accepted input without any values if `level` was supplied, and gave an unclear error for a missing value in `prior`. [`cpm.all()`](https://matthewasisgress.github.io/cpfa/reference/cpm.all.md) gave unclear errors for input without columns, for two columns with the same name, and for columns that contain neither numbers nor factors. | Clear errors |
| 55 | [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) and [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) gave unclear errors, such as `missing value where TRUE/FALSE needed`, for missing, infinite, or empty values in `nfac`, `nfolds`, `prior`, `seeds`, and most tuning parameters, for more than one value in `cmode`, `nfolds`, or `pcarot`, and for `NA` in `verbose`, `parallel`, and `light`. [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) ignored a missing value in `nfac`. The `kcv` functions did not fully check `foldid` when called directly. | Clear errors at the start |
| 56 | [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) returned descriptive statistics for `type.out = c("measures", "measures")`. | Repeated values are used once |
| 57 | [`predict()`](https://rdrr.io/r/stats/predict.html) gave a misleading error when new data had three modes and the original data had four, or the other way around. | Clear error |
| 58 | [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md) gave unclear errors for two values in `smethod`, for missing values in `props`, and for an `Amat` that is not a list of matrices (Parafac2). The distributions in `technical` gave unclear errors or missing data for two values in `dname` and for missing, infinite, or repeated parameters. A warning about `Dmat` said `modes = 3` when `modes` was 2. | Clear errors, and a correct warning |
| 59 | [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) gave unclear errors for a `level` that is empty or has repeated values. It accepted an `fbeta` that is negative, zero, infinite, or missing. | Clear errors. `fbeta` must be greater than zero |
| 60 | [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md) gave unclear errors for more than one value in `cmeasure` or `cmode`. | Clear errors |
| 61 | [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md) with `type = "conditional"` warned that importance could not be calculated for a model with one feature. It was in fact calculated, as marginal importance. | The warning says so |
| 62 | Eight help files did not match the code in some places (listed in section 8). | Help files corrected, code unchanged |
| 63 | In the vignette, two inline examples lacked quotes, one setting had no effect, two references were never cited, and two were in the wrong place. | Corrected |
| 67 | A `pcarot` that is not valid, such as `"varmax"`, gave unrotated loadings without a warning. | Clear error |
| 68 | A negative `decay` was accepted for NN, although it rewards large weights instead of limiting them. For PLR, a negative `lambda`, or a single value with three or more folds, gave an error from **glmnet**, but only after the component models had been fit. | Clear errors at the start |
| 69 | [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md), and [`predict()`](https://rdrr.io/r/stats/predict.html) gave unclear errors, such as `subscript out of bounds`, for a list without elements or with both matrices and arrays. [`predict()`](https://rdrr.io/r/stats/predict.html) did the same for an empty `method`. | Clear errors |
| 70 | [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md) accepted missing and infinite values in `Amat` and `Emat` for Parafac and PCA, so the simulated data contained them too. For Parafac2, matrices in `Amat` could have fewer rows than components if `pf2num` was left out, but not if it was supplied. | Clear errors |
| 71 | Bug 41 also affects the hypergeometric distribution in [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md): whole numbers with rounding error gave a misleading error. For the negative binomial distribution, they were not rounded either. `TRUE` and `FALSE` were accepted as numbers if another parameter was a number. | Values are rounded, and `TRUE` and `FALSE` give a clear error |
| 72 | [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md) changed the layout of the plot window (`mfrow`) and did not restore it. | Restored, also after an error |
| 73 | [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md) ignored `cmode` without a warning for Parafac2, and for PCA with an array if `cmode` was 1 or 2. | Warning |
| 74 | For classification, SVM estimated class probabilities in every fold, although only class labels are used there. **e1071** needs a cross-validation of its own for them, so SVM took about twice as long as necessary. | Probabilities are only estimated for the final model. The cross-validation error is the same, but fewer random numbers are used (section 7) |
| 75 | For Parafac, `Phi` in the output of [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) was a list with empty elements, although the help file says `NULL`. In the output of [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), lists in `train.weights` for weights that a model does not have contained one element, and not one for each split. | `Phi` is `NULL`, and each list has one element for each split |
| 76 | More statements in the help files did not match the code (listed in section 8). | Help files corrected |
| 80 | [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md), and [`predict()`](https://rdrr.io/r/stats/predict.html) gave unclear errors, such as `missing value where TRUE/FALSE needed`, for text in `x`, `z`, `newdata`, or `newdata.z`. [`predict()`](https://rdrr.io/r/stats/predict.html) also did this for new data without observations and, for PCA, for new data with fewer modes than the original data. For PCA and PLR, new data without observations gave output without rows, and a warning. | Clear errors |

91 \| For classification, RF never finished if all features had the same
value for all training observations of a fold, because `randomForest()`
does not end in this case. This is rare. It happens, for example, if all
observations but one are identical. \| Clear error \|  
92 \|
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
and [`predict()`](https://rdrr.io/r/stats/predict.html) did not detect
complex numbers. For `z`, and for `x` with PCA, SVM, RF, and NN
discarded the imaginary parts after scaling. The only hint was the
warning `imaginary parts discarded in coercion`. All other cases gave an
unclear error, such as `unimplemented complex function`. \| Clear error
\|  
93 \|
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
and [`predict()`](https://rdrr.io/r/stats/predict.html) gave unclear
errors, such as `a dimension is zero`, for data in which a mode has no
levels. For most methods and models,
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
and
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
also did so if all values of `x` were the same. \| Clear errors \|  
94 \| In
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), a
value in `plot.measures` that does not exist was ignored without a
warning if at least one other value did exist, as in
`c("acc", "bogus")`. Uppercase letters were not recognized, unlike in
[`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md).
\| Clear error. Uppercase letters are accepted \|  
95 \|
[`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md)
ignored `scale.remode`, `scale.abmode`, `sign.remode`, and `sign.abmode`
without a warning if only one of the two that belong together was
supplied. The help file says that both are needed. \| Clear error. For
PCA, all four are still ignored, as the help file says \|  
96 \|
[`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) and
[`cpm.all()`](https://matthewasisgress.github.io/cpfa/reference/cpm.all.md)
counted an infinite value as one more class. \| Clear error \|  
98 \| For Parafac and Parafac2,
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
and
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
gave unclear errors, such as
`'x' must be an array of at least two dimensions`, if all values of `x`
were extremely close to zero. With 1,000 values, this happens when their
typical size is below about 3e-12. \| Clear error that suggests
multiplying `x` by a constant \|

## 4. Regression with `family = "gaussian"`

### Example

``` r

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
|----|----|----|
| PLR | Penalized linear regression (**glmnet**) | `alpha`, `lambda` |
| SVM | Epsilon-regression with a radial kernel (**e1071**) | `gamma`, `cost`, and the new `epsilon` |
| RF | Regression trees (**randomForest**) | `ntree`, `nodesize` |
| NN | Linear output unit, squared error (**nnet**) | `size`, `decay` |
| GBM | Squared error (**xgboost**) | `eta`, `max.depth`, `subsample`, `nrounds` |
| RDA | Not available |  |

If `method` is not provided, the five available methods are used. If RDA
is requested along with other methods, it is dropped with a warning. If
only RDA is requested, there is an error. No other method was added in
place of RDA.

### How it works

- **Tuning:** The parameters with the lowest cross-validated mean
  squared error are selected.
- **Units:** The response in each training set is standardized before
  tuning, because SVM and NN otherwise depend on its units. Without
  this, multiplying the response by 1,000 dropped the training R-squared
  of SVM from .78 to .01. Predictions, errors, and performance measures
  are returned in the original units.
- **Stored models:** Models in `opt.model`, `lambda`, and `epsilon` are
  on the standardized scale. The new output elements `ycenter` and
  `yscale` convert them back. For example, multiply PLR coefficients by
  `yscale`, and then add `ycenter` to the intercept.
- **Performance measures:** `mse`, `rmse`, `mae`, `mdae` (median
  absolute error), `rsq`, and `cor`. R-squared compares predictions to
  the mean of the test set, so it can be negative. Both `rsq` and `cor`
  are missing when a test split has one observation, and a box plot is
  skipped with a warning if its measure is missing in every split.
- **Ignored arguments:** `prior`, `stratify`, and `threshold` only apply
  to classes. Each is ignored with a warning.

### What changed in each function

| Function | Change |
|----|----|
| [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) | `family` accepts `"gaussian"`, `parameters` accepts `epsilon`, and output includes `ycenter` and `yscale` |
| [`rpm()`](https://matthewasisgress.github.io/cpfa/reference/rpm.md), [`rpm.all()`](https://matthewasisgress.github.io/cpfa/reference/rpm.all.md) | New. Regression versions of [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) and [`cpm.all()`](https://matthewasisgress.github.io/cpfa/reference/cpm.all.md) |
| [`predict()`](https://rdrr.io/r/stats/predict.html) | Returns predicted values. `type = "prob"` gives an error for regression |
| [`print()`](https://rdrr.io/r/base/print.html) | Shows mean squared error |
| [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md) | `cmeasure` defaults to `NULL`, which means accuracy for classification and `rmse` for regression |
| [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md) | Uses the regression measures. Importance is the measure before shuffling minus the measure after, so an important feature is positive for `rsq` and **negative** for `rmse` |
| [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md) | New last argument `family`. With `"gaussian"`, simulates a numeric response with the correlations in `corresp` |

### Warning about Parafac2

In Parafac2, the signs of all last-mode weights for any single
observation can be reversed without changing the fit, unless those
weights are constrained ([Helwig,
2013](https://ideas.repec.org/a/spr/psycho/v78y2013i4p725-739.html)).
This can make them poor predictors for both classification and
regression.

A non-negative constraint on the last mode helps when the true weights
are positive. In simulations of this case, test accuracy for PLR was .50
without the constraint and .85 with it. When the true weights had both
signs, accuracy was close to chance either way (about .55), because the
signs cannot be recovered.

This is a property of the model and not a bug. There is now a warning
when the last mode is not constrained to be non-negative, and the help
files explain why. Your own examples already use this constraint, so
they do not trigger the warning.

## 5. Probability measures and ensembles

### Measures based on class probabilities

[`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
needs predicted class labels, so its measures depend on a threshold. The
new function
[`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md) uses
the predicted probabilities themselves.
[`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md)
does this for several models at once and also accepts output from
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
in which case it uses the same train-test splits:

``` r

output <- cpfa(...)      # any classification output
ppm.all(output)$mean     # mean across the train-test splits
```

| Measure | Meaning | Better |
|----|----|----|
| `auc` | Area under the ROC curve: the chance that a positive case gets a higher probability than a negative case | Higher |
| `ap` | Average precision: a summary of the precision-recall curve | Higher |
| `logloss` | Logarithmic loss: confident mistakes are penalized heavily | Lower |
| `brier` | Brier score: mean squared error of the probabilities | Lower |
| `ece` | Expected calibration error: the gap between predicted probabilities and observed proportions | Lower |

- **Three or more classes:** `auc` compares each class with all others
  and averages over classes. With `multi = "ovo"`, it compares pairs of
  classes instead (Hand and Till, 2001).
- **Threshold measures are still the default:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md),
  and
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
  work as before and do not use the new measures.
- **Unbalanced classes:** Unless you set `prior`, all methods give the
  classes equal weight. Predicted probabilities then describe balanced
  classes, so `logloss`, `brier`, and `ece` can look worse than `auc`
  when classes are unbalanced.

### Ensembles

[`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
takes output from
[`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
or [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
and combines models that are already fit. No component model is fit
again.

- **Classification:** Class probabilities are averaged, and the class is
  chosen from the average. The possible methods are PLR, SVM, NN, and
  GBM. RF and RDA are left out with a warning, because they ignore
  `prior` (see the next heading). If no other method is available, there
  is an error.
- **Regression:** Predicted values are averaged, in the original units
  of the response. `prior` is not used for regression, so RF can be
  included.
- **Which ensembles:** One for each number of components (e.g.,
  `fac.2ens`), and one for all models together (`fac.allens`).
- **Weights:** Equal weights by default. With `weights = "stack"`,
  weights are estimated by cross-validation within the training set, so
  the test set is never used. You can also supply your own.
- **With output from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md):**
  Single methods and ensembles are evaluated on the same test sets, with
  both the threshold and the probability measures.

In a simulation with 80 classification and 36 regression data sets,
ensembles of the possible methods were better than the average single
method. They did not beat the best single method, but that method is
only known after looking at the test set:

|  | Average single method | Equal weights | Stacking | Best single method |
|----|----|----|----|----|
| Accuracy | .615 | .645 | .643 | .675 |
| Area under the ROC curve | .685 | .726 | .722 | .747 |
| Brier score (lower is better) | .327 | .296 | .298 | .291 |
| R-squared (regression) | .385 | .475 | .533 | .555 |

Stacking helped for regression, where some methods were much worse than
others. For classification, it was no better than equal weights, so
equal weights are the default.

### Methods that handle class imbalance differently

For classification, PLR, SVM, NN, and GBM use inverse probability
weights based on `prior`. RF and RDA ignore `prior` and use uniform
priors.

The table shows what this means in practice. Each method was fit to two
normal classes with means of 0 and 2, where 80 percent of the
observations belong to the first class. The numbers are cutoffs: the
value at which the predicted class changes. They should move when
`prior` changes:

| `prior`      | Correct value | PLR  | SVM  | NN   | GBM  | RF   | RDA  |
|--------------|---------------|------|------|------|------|------|------|
| Not supplied | 1.00          | 1.05 | 1.09 | 1.05 | 1.05 | 1.17 | 1.07 |
| `c(.5, .5)`  | 1.69          | 1.73 | 1.75 | 1.63 | 1.63 | 1.17 | 1.07 |
| `c(.2, .8)`  | 2.39          | 2.41 | 2.25 | 2.35 | 2.51 | 1.17 | 1.07 |

- **RF and RDA** do not move at all. They agree with the other methods
  only when `prior` is not supplied, because all of them then give the
  classes equal importance.
- **SVM** now moves like PLR, NN, and GBM. In 1.3.3, its cutoffs were
  1.71, 1.75, and 1.89 (bug 42).
- **New warning:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  give a warning when RF or RDA is used with PLR, SVM, NN, or GBM. It
  lists the methods in each group and says not to compare their
  performance as if they share the same cost settings. There is no
  warning for regression, or when only RF and RDA are used, because
  these two share the same setting.
- **Same warning in
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md):**
  This function compares all methods to choose the best number of
  components, so it gives the warning too. It does not if there is only
  one number of components.
- **Default for `method`:** The default is still all six methods, so a
  call without `method` now gives this warning.
- **Vignette:** Example 2 compared PLR and RF, and then combined them
  into an ensemble. It now uses GBM instead of RF.
- **Help files:** The examples for
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md),
  and
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md)
  use RF or RDA with other methods to show how each one is set up. I
  left them as they are, so they now give the warning.

## 6. Arrays from unstructured text: now in package **autocpfa**

`autocpfa()` and its related functions let a language model read texts
and propose arrays. They were developed in this folder and never
committed. On December 29, 2026, I moved them to a separate package,
**autocpfa**, as you asked. It uses **cpfa** 1.4.0 or later. Everything
about these functions, including the reviews of them, is now in
`BUGS_AND_CHANGES.md` of that package.

**What this changed in cpfa:**

- **Files:** 11 R files, eight help files, and eight test files were
  moved. All other files in `R/`, `man/`, and `tests/` are unchanged,
  because none of them used these functions.
- **`NAMESPACE`:** Five methods and 14 imported functions were removed.
  Three of these functions were already imported but not used in 1.3.3:
  [`layout()`](https://rdrr.io/r/graphics/layout.html),
  [`mtext()`](https://rdrr.io/r/graphics/mtext.html), and
  [`devAskNewPage()`](https://rdrr.io/r/grDevices/devAskNewPage.html).
- **`DESCRIPTION`:** **ellmer** and **jsonlite** are no longer
  suggested, and the last two sentences of the description were removed.
  **tools** is no longer listed under `Imports`, because nothing else
  used it.
- **Text:** `README.md`, `README.html`, and the vignette had one
  sentence each about `autocpfa()`, and `ChangeLog` had one entry. All
  were removed, and the later entries in `ChangeLog` were renumbered.

**How this was checked:** All tests pass, with the settings for CRAN and
without them, and `R CMD check --as-cran` gives no errors and no
warnings (section 8). A scan of the code shows that every import is used
and that none is missing. The names of these functions and of the
packages that only they need no longer appear in the package.

Some numbers in section 8 still include these functions, such as the
number of random changes to the code that were tried in the thirteenth
review.

## 7. Changes that can affect existing code

**Now an error**

- Factor levels in `y` that are not in the order 0, 1, 2, and so on (bug
  1)
- Labels in
  [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
  that are missing from `level` (bug 9)
- New data for PCA whose modes differ from those of the original data,
  in [`predict()`](https://rdrr.io/r/stats/predict.html) (bug 90). This
  includes a matrix instead of an array, even if its columns are in the
  right order.
- The invalid input listed in section 3, most of which already failed in
  a less clear way. Seventeen cases did run before:
  - A zero in `prior` with only RF or RDA, which do not use `prior`
  - A missing value in `level` in
    [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
  - Input without any values in
    [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md),
    if `level` was supplied
  - An `fbeta` in
    [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
    that is negative, zero, infinite, or missing
  - A missing value in `nfac` in
    [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  - An infinite parameter of a distribution in
    [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md),
    which gave missing data
  - PCA with as many components as observations, where the last
    component is only rounding error
  - A `pcarot` other than `"unrotated"` and `"varimax"`, which gave
    unrotated loadings (bug 67)
  - A negative `decay` for NN (bug 68)
  - Missing or infinite values in `Amat` or `Emat` for Parafac and PCA,
    and matrices in `Amat` with fewer rows than components for Parafac2,
    in
    [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)
    (bug 70)
  - `TRUE` or `FALSE` as a parameter of a distribution in
    [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)
    (bug 71)
  - Values in `props` that are too small for one of the classes in
    [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)
    with `smethod = "eigende"` (bug 64)
  - Complex numbers with SVM, RF, and NN, if they were in `z` or, for
    PCA, in `x` (bug 92)
  - Data in which all values are the same, for some methods and models
    (bug 93)
  - A value in `plot.measures` that does not exist, next to one that
    does, in
    [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
    (bug 94)
  - Only one of two arguments that belong together in
    [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md),
    such as `scale.remode` without `scale.abmode` (bug 95)
  - Infinite values in
    [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
    and
    [`cpm.all()`](https://matthewasisgress.github.io/cpfa/reference/cpm.all.md)
    (bug 96)

**New warning**

- Parafac2 without a non-negative constraint on the last mode (once per
  call to
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md))
- Component models that ended abnormally because of a constraint (once
  per call to
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  with the number of affected splits)
- RF or RDA together with PLR, SVM, NN, or GBM for classification,
  including the default for `method` (once per call to
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  and in
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md)
  if there are two or more numbers of components)
- `cmode` in
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md),
  if it is ignored (bug 73)

**Different output**

- In
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  output, `family` is now the value that was used, such as `"binomial"`.
  Before, it was whatever was supplied. `method` is now in uppercase, in
  a fixed order, and without repeats.
- [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  output has three new elements: `ycenter` and `yscale`, which are
  `NULL` for classification, and `cflag`, which is `NULL` for PCA.
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  output also has `priorweights`.
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  output also has `origdim`, which is `NULL` for Parafac and Parafac2
  (bug 90).
- In
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  output, `sscales` is `Inf` for a component without any variance.
- [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  now fits a repeated value in `nfac` once instead of once per repeat.
- [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  now returns performance measures, and not descriptive statistics, for
  `type.out = c("measures", "measures")` (bug 56).
- For RDA with three or more classes,
  [`predict()`](https://rdrr.io/r/stats/predict.html) with
  `type = "prob"` now returns a one-row matrix for a single new
  observation, like the other methods. Before, it returned a vector.
- For GBM when the last class has no training observations,
  probabilities now have a column for that class, and the other
  probabilities differ slightly (e.g., .94 instead of .95).
- Random numbers that your own code draws after a call to
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  differ for Parafac and Parafac2, because the weights of each test set
  are now estimated once instead of twice. Results from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  itself do not change. Setting a seed after the call avoids this.
- For PLR, classification results differ in most cases (bugs 44 and 45).
  `alpha`, `lambda`, and probabilities nearly always change, and some
  labels do too. The cross-validation error is not weighted anymore. In
  the stored **glmnet** object, `cvm` now contains the deviance.
- For SVM, classification results differ when the classes have different
  weights (bug 42). With equal weights, they differ only where the
  probabilities contradicted the model (bug 43). In 1,379 simulated data
  sets, this was the case for 4 percent with random folds, which are the
  default, and for 12 percent with folds that had equal class
  proportions. SVM then fits at least one more model, which uses random
  numbers. Methods and component models that are fit later can therefore
  differ, as they would with another seed.
- If SVM is used for classification, all results that are based on later
  random numbers differ, as they would with another seed. SVM now needs
  fewer random numbers (bug 74). This affects the class probabilities of
  SVM itself, RF, NN, and GBM, and component models for further values
  in `nfac`. For the same component weights, the cross-validation error
  and the selected settings of SVM do not change. Results for a numeric
  response, and for calls without SVM, do not change either.
- In
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  output, `Phi` is `NULL` for Parafac. In
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  output, each list in `train.weights` has one element for each split
  (bug 75).
- Data from
  [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)
  differ for the same seed if a class was missing in one of the
  simulated sets of labels (bug 64).
- Predictions differ for new data with the same column names as the
  original data in another order (bug 78).
- For GBM, results can differ if `subsample` or `nrounds` were not in
  increasing order (bug 89).
- Predictions from RDA, and from PLR with three or more classes, differ
  for observations with extreme values if their probabilities were `NaN`
  (bug 82).
- If random folds would leave out a rare class, other folds are used
  (bug 81). Most of these calls stopped before. NN, GBM, and SVM with
  three or more classes ran, but at least one of their models never saw
  this class, so their results differ in this case.
- In the output of
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  `y` is an ordinary factor if the input was an ordered factor (bug 79).
- Output saved with 1.3.3 still works, but SVM and PCA need some care:
  - With output from
    [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
    [`predict()`](https://rdrr.io/r/stats/predict.html) now applies
    `prior` to SVM, so its predictions can change. Predictions from the
    other methods stay the same.
  - Output from
    [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
    does not contain the class weights.
    [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
    therefore returns the same values as in 1.3.3, and SVM does not
    follow `prior` in
    [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md)
    and
    [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md),
    which give a warning about this. Create the output again before you
    use these two.
  - With output from
    [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
    for PCA, [`predict()`](https://rdrr.io/r/stats/predict.html) cannot
    check the modes of new data (bug 90).
- Results affected by the other bugs in section 1 are different. Three
  of these are easy to miss:
  - For SVM with three or more classes,
    [`predict()`](https://rdrr.io/r/stats/predict.html) with
    `type = "prob"` can return its columns in a different order than
    before (bug 4). Code that uses column positions may need a change.
  - [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
    values can differ. `nvalid` can be lower (bug 3) or higher (bugs 49
    and 85).
  - Average F-scores can be lower, because a test set without true
    positives now counts as 0 (bug 85).
- Results for Parafac and Parafac2 models can differ in these cases:
  - Models that ended abnormally (bug 32)
  - Constraints on the classification mode other than non-negativity
    (bug 33)
  - Some Parafac2 predictions for one or a few new observations (bug 34)
  - Parallel runs with two or more values of `nfac`, which now use
    different random numbers (bug 36)

**Different computing time**

- GBM now uses a single thread, so `parallel = FALSE` really means that
  nothing runs in parallel. Where **xgboost** supports several threads,
  which is usual on Linux and Windows, it used all cores before. With
  very many observations, GBM can therefore take longer there. Results
  can also differ slightly, because several threads do not always add
  numbers in the same order (this is what the documentation of
  **xgboost** says; I could not test it on macOS). In a test with 20,000
  observations, one thread needed 2.4 seconds to compare 16 settings in
  five folds. `parallel = TRUE` still uses several cores. This change
  needs **xgboost** 1.5.0.2 (from 2021) or later, which `DESCRIPTION`
  now requires.

No existing arguments were moved or removed. The usage line of
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
lists the values of `type.out` in a different order, but the default is
the same (bug 30). The default of `cmeasure` in
[`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md)
changed from `"acc"` to `NULL`, which still means accuracy for
classification.

## 8. How the changes were checked

- **Existing classification results:** 1.3.3 and 1.4.0 were run on the
  same data and compared. This covered binary and multiclass problems,
  all three component models, three-way and four-way arrays, additional
  features, alignment, importance, plots, printing, parallel computing,
  and simulation. Of 1,603 values, 1,185 are identical. Most of the
  others only differ because SVM now uses fewer random numbers (bug 74),
  which affects everything that is calculated after it. To check this, I
  made a copy of 1.4.0 in which SVM uses as many as before. In this
  copy, 1,450 values are identical. Of the other 153, 8 are stored
  Parafac2 weights that differ by less than 0.002 (bug 35), 45 come from
  parallel runs with two component models (mostly bug 36), 85 contain
  results from PLR or SVM (bugs 42 to 46), and 15 are empty parts that
  are now `NULL` (bug 75). Run times and the stored model objects were
  not compared.
- **Random input:** Both versions were also run on 4,292 random sets of
  valid classification input, and on 578 more with parallel computing.
  They varied the component model, methods, number of components and
  classes, additional features, priors, folds, and classification mode.
  Every difference comes from a bug or change listed in this document.
  This was done before the fifth review.
- **Changes to PLR and SVM in the fifth review:** 144 regression and 288
  classification data sets were run right before and after these
  changes. All regression results are identical. The classification data
  sets were small and had folds with equal class proportions, which
  makes bug 43 likely, and SVM skipped a setting in 139 of them. In the
  other 149, all component weights and all results from RF, NN, RDA, and
  GBM are identical.
- **Output of [`predict()`](https://rdrr.io/r/stats/predict.html):**
  Before the fifth review, all 180 objects returned for the three
  component models, two and three classes, the six methods, and every
  `type` were identical, including row and column names. With
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  output that was saved with 1.3.3, predictions from 1.4.0 are still
  identical for all methods except SVM. The new SVM labels agree with a
  calculation by hand.
- **[`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
  against tables calculated by hand:** 1.4.0 was correct in all but 4 of
  7,424 random cases. In those 4, the input itself does not settle which
  label is meant.
- **Permutation importance for regression:** Importance was calculated
  again without using any **cpfa** function, for 20 setups that varied
  the methods, component model, number of components, additional
  features, importance type, and `safealign` options. All values agree
  to within rounding error. In a linear model with unrelated features,
  the change in `mse` should be -12.5, 0, and -50.
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
  gave -12.54, 0.00, and -49.60.
- **Bugs:** Each code bug was reproduced in 1.3.3 and tested again in
  1.4.0. The exception is bug 26, which needs an older version of
  **xgboost**.
- **PLR and SVM for classification:** The selected `alpha` and `lambda`,
  the cross-validation error, and the predictions of PLR match a
  cross-validation written out by hand with **glmnet** in 70 data sets.
  In 370 data sets, the Brier score improved from .347 to .295 for PLR
  (best possible: .278) and from .356 to .317 for SVM. Accuracy averaged
  over the classes went from .783 to .785 for PLR, and from .737 to .762
  for SVM.
- **Regression against direct calls:** For PLR, SVM, and GBM, the
  cross-validation errors, selected parameters, and predictions match
  direct calls to **glmnet**, **e1071**, and **xgboost**. RF and NN are
  random, so they cannot match exactly. Their cross-validation errors
  were within the range of 20 direct runs.
- **Regression on simulated data:** For all three component models,
  R-squared on new observations was between .55 and .76. The population
  value in the simulation is .75.
- **Units:** Multiplying the response by values from 0.0001 to 1,000,000
  did not change the selected parameters. Converted back to the original
  units, predictions agreed to within 0.1 percent.
- **Help files:** Every example runs, including those that CRAN skips.
  In 1.3.3, `R CMD check` ran none of them. Now it runs nearly all. The
  first example of `cpfa` and of `pficpfa` takes about 13 seconds each
  and only runs with `--as-cran`.
- **`R CMD check --as-cran`:** No errors, no warnings, and no notes. The
  result is the same when only the required packages are available. In
  earlier checks, there was one note about a link in `README.md`,
  because the whole website, `r-pkg.org`, was down for some time
  (December 29, 2026).
- **Probability measures:** All five measures agree with their
  definitions, written out separately, in 6,000 random cases. The area
  under the ROC curve also agrees with package **pROC** in 2,729 cases.
- **Ensembles:** In the fifth review, 5,520 combined predictions and
  2,796 predictions of PLR and SVM were calculated again from the stored
  component weights with direct calls to the modeling packages. All
  agree, and so do the measures. Of 2,760 sets of stacking weights,
  2,757 agree. The other three differ by up to .08, because rounding
  error alone can change the SVM probabilities from **e1071** by up to
  .03. With the same probabilities, they agree as well.
- **Bugs 32 to 36, 42 to 47, 49 to 61, 64 to 75, and 77 to 98:** Each
  was reproduced in 1.3.3 and tested again in 1.4.0. The rates in
  section 1 come from simulations.

All checks used R 4.6.2 on macOS. Windows, Linux, and older versions of
R were not tested.

### Unit tests

The folder `tests/testthat/` has 297 tests with 5,839 checks. The tests
cover every function, including internal ones, and take about two
minutes. `R CMD check` runs them automatically. Results are compared
with calculations by hand or with direct calls to the modeling packages
where possible. On CRAN, 29 of the tests are skipped (see “Review for
CRAN” below).

- **Coverage:** The tests run 99.8 percent of the code (3,818 of 3,827
  statements before the fifteenth review). Most of the others are error
  messages.
- **Two ways to run them:** With
  [`testthat::test_local()`](https://testthat.r-lib.org/reference/test_package.html),
  54 of the tests used to fail. The reason was a mistake of mine: a
  helper function in the tests was called `tune()`, like a function in
  **e1071** that was found first. It is now called `tfit()`, in
  `helper-data.R` and the five test files that use it. All tests now
  pass with `test_local()` and with `R CMD check`.
- **Random numbers:** The tests use fixed seeds. To find tests that only
  pass by luck, they were also run about 40 times with other seeds or
  other data, and about 15 tests were made sturdier. No new bug in the
  package turned up, apart from more detail on the Parafac2 predictions
  in section 9. If you change the seeds, a few tests can still fail
  because the special case they need does not occur. In the fourth
  review, the tests that run on CRAN were run with six more sets of
  seeds. Only two checks for a special case failed, and with the fixed
  seeds both are far from their limits. In the fifth review, the changed
  test files were run with three more sets of seeds. Again, only checks
  for special cases failed. Two of the new tests were made sturdier and
  are now skipped on CRAN. In the sixth review, the three changed test
  files were run with 5 to 40 more sets of seeds and data. One new test
  was made sturdier. After that, only checks for special cases in two
  older tests failed.
- **Do the tests notice mistakes?** Two checks were done with changed
  copies of the package. Later reviews repeated them for the code that
  had changed:
  - *Undoing the fixes:* Each fix was undone, one at a time (251
    changes, 40 of them in the sixteenth review). At first, some went
    unnoticed (45 of 116 in the third review, 7 of 157 in the fourth,
    and 1 of 59 new ones in the fifth), so the tests were made stricter.
    Now all of them are noticed.
  - *Small changes:* All 4,001 possible small changes of certain kinds
    were tried, one at a time, such as `>` to `>=` or 1 to 2. At some
    point, 674 of them went unnoticed, which led to new tests for 363. I
    read the other 311 one by one. They do not change results, except in
    exact ties or for settings that the package never uses. Examples are
    starting values that are overwritten, constants that cancel out, a
    second check of the same input, and the text size in a plot.
  - *Small changes in the fourth review:* After some tests were
    rewritten, 1,028 of these small changes were tried again, all in the
    files whose tests changed most. All are noticed, except for two that
    do not change any result. The remaining changes were not tried
    again.
  - *Small changes in the fifth review:* All 213 small changes to the
    corrected code for PLR and SVM were tried (`kcv.plr.R`, `kcv.svm.R`,
    `svmhelper.R`, and `svmcheck.R`). Of these, 180 are noticed. I read
    the other 33 one by one. They do not change results, except in near
    ties. Two of them use a median instead of a mean in the new check of
    SVM probabilities, which gave the same decision in all tests.

### Review for CRAN

In the fourth review, all changes were searched for patterns that often
fail `R CMD check` or a manual check by CRAN:

| Pattern | Found in my changes | Now |
|----|----|----|
| Hidden functions of other packages (`:::`) | No `:::`, but some tests reached hidden functions in other ways, such as [`asNamespace()`](https://rdrr.io/r/base/ns-internal.html) | Tests only call exported functions of other packages |
| Files written outside the temporary directory | None. No function and no test wrote a file | No change needed |
| Changes to the global environment | One. My first fix for bug 35 stored the state of the random numbers there | Removed. The weights are estimated once, so the state is not needed |
| Tests that repeat the package’s own mistakes | Eight tests compared results with other **cpfa** functions, so both sides could share a mistake | Replaced by direct calls to the modeling packages, calculations written out in the test, and data for which the correct result is known |

Some other things were changed for the same reason:

- **Threads:** On CRAN, the tests use two threads at most. Since the
  fourteenth review, GBM uses one thread everywhere. Tests that start
  worker processes are skipped there.
- **Time:** The slowest tests are skipped on CRAN. The others take about
  70 seconds.
- **Tests that depend on luck:** Some tests need a special case, such as
  components that come out in a different order. Rounding on another
  computer could change this, so these tests are skipped on CRAN. To
  imitate another computer, the tests that run on CRAN were also run
  three times with data that differ in the 13th digit. All passed.
- **Left behind by the tests:** Running all tests leaves no new files,
  global objects, options, environment variables, or open connections.
- **Style:** Spacing, indentation, braces, quotes, and the form of
  conditions and functions were compared with the original code. Where
  mine differed, it was changed to match, also in the help files and
  tests. The code of 1.3.3 has no comments. As you asked, I later
  removed all 304 of mine from the `.R` files, 34 in the code and 270 in
  the tests. For R, the code is exactly the same as before.

### Mistakes in the first version of 1.4.0

These were introduced in commit `060a0b6` and found in the second
review, except for the last two. The second to last was found in the
fifteenth review, and the last one was made in the second. All are
fixed. They are not in the counts above, which only cover problems in
1.3.3.

| Function | Mistake | Now |
|----|----|----|
| [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) | A factor with a numeric vector gave wrong results or an error when both used the labels 1, 2, and so on. This worked in 1.3.3. | Correct (bug 6) |
| [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md), [`predict()`](https://rdrr.io/r/stats/predict.html) | Column names of `z` were missing from the component weights and PLR coefficients in the output. | Names are the same as in 1.3.3 |
| [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) | GBM stopped with an error when the last class had no training observations. This worked in 1.3.3. | Works for any missing class (bug 27) |
| [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) | With `family = "gaussian"` and all six methods listed, RDA was dropped without a warning. | Gives a warning |
| [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md) | With one test observation, importance was not always 0, although shuffling a single value changes nothing. | Always 0 |
| [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) | With `family = "gaussian"` and one test observation per split, a box plot of `rsq` or `cor` stopped the function at the end of the run. | Skipped with a warning (bug 29) |
| [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) | For PLR with a numeric response and three or more folds, `kcv.error` was an average across observations. For all other methods, it is an average across folds, so the errors could not be compared exactly if folds had different sizes. In an extreme example with folds of 11, 6, and 6 observations, it was .62 instead of .68. | An average across folds for all methods |
| [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) | The correction for a factor with a numeric vector, made in the second review, did not match labels with many decimals, such as 1/3. | Matched exactly |

### Your review of the five new functions

The sixth review covered
[`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md),
[`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md),
[`rpm()`](https://matthewasisgress.github.io/cpfa/reference/rpm.md),
[`rpm.all()`](https://matthewasisgress.github.io/cpfa/reference/rpm.all.md),
[`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md),
and their help files. I tested each of your points before changing
anything, and nearly all of them were right. These problems are not in
the counts above, because 1.3.3 does not have these functions.

| Function | Problem | Now |
|----|----|----|
| [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md) | Rounding error could make the probability of an ensemble slightly larger than 1. Both [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md) and [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md) then stopped with an error. This also happened with the default weights, for nine neural networks and two clearly separated classes. | Supplied weights are divided by their sum, and probabilities are limited to 1 |
| [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md) | A matrix of weights without rows gave an unclear error. An empty `method`, or one that leaves only one model, gave a misleading error. | Clear errors |
| [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md) | `level` gave an error when used with output from [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md). | Ignored with a warning, because the output contains the class labels |
| [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md) | A missing value in `prior` gave an unclear error. A missing value in `level`, an array with three dimensions, and input without values were accepted. | Clear errors |
| [`rpm()`](https://matthewasisgress.github.io/cpfa/reference/rpm.md), [`rpm.all()`](https://matthewasisgress.github.io/cpfa/reference/rpm.all.md) | Infinite values and input without values gave measures of Inf, NaN, or NA. | Clear errors |
| [`rpm.all()`](https://matthewasisgress.github.io/cpfa/reference/rpm.all.md), [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md) | Input without any model, and two models with the same name, gave unclear errors. `ppm.all(list())` returned `NULL`. | Clear errors |
| [`rpm.all()`](https://matthewasisgress.github.io/cpfa/reference/rpm.all.md) | A text column in `x` gave an error about `y`. This was not in your review. | The error names `x` |
| [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md), [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md) | Output that was saved with 1.3.3 was used without a warning, although SVM does not follow `prior` there (section 7). | Warning |

- **Help files:** In the examples for
  [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md)
  and
  [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md),
  one of the two values for `gamma` was 0, with which SVM ignores the
  data. The values are now 0.01 and 0.1. The help file for
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  now says which ensembles a matrix of weights creates, when RF and RDA
  give an error instead of a warning, which results are random, and that
  undefined measures are left out of the summary. A few error messages
  were also reworded as you suggested.
- **References:** All nine agree with public records. For Naeini et
  al. (2015), the volume and issue were added, as you suggested.
- **Tests:** All fixes in the table have tests. To see whether the tests
  notice mistakes, each fix was undone or changed, one at a time (32
  changes). One change went unnoticed at first, so its test was made
  stricter. Now all 32 are noticed.

In a few places, I came to a different result or did something slightly
different:

- **Lower limit of 0:** You suggested limiting probabilities to the
  range from 0 to 1. Only the upper limit is needed. Weights and
  probabilities are never negative, so neither is their sum.
- **Models by position:** Finding models by position in
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  could not go wrong, because methods are always stored in the same
  order. Finding them by name is still safer, so this was changed.
- **`nfolds` and clusters:** These already worked. If `nfolds` is larger
  than the training set, there is a clear error. If you supply a
  cluster, the modeling packages are loaded on it (tested with two
  workers).
- **Random numbers with equal weights:** You wrote that these only
  matter for Parafac2 with `newdata`. They also matter for Parafac2
  without `newdata`, because
  [`predict()`](https://rdrr.io/r/stats/predict.html) estimates the
  weights of the training data again. Output from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  is not affected, because it contains the weights. The help file says
  this now.

### Checks in the seventh review

Most of the seventh review was about `autocpfa()` (section 6). These
checks were for the rest of the package:

- **Small changes:** I tried all 191 small changes to
  [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
  and
  [`cpm.all()`](https://matthewasisgress.github.io/cpfa/reference/cpm.all.md),
  such as `>` to `>=` or 1 to 2, one at a time. I added tests for those
  that went unnoticed. All are noticed now, except for two that do not
  change any result.
- **Saved output:** Output from
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  and
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  gives the same results after it is saved and loaded in a new session.
- **Old files:** There was nothing of mine to remove in **cpfa**. A few
  unused variables are from the original code, and I left them.
- **A mistake in my tests:** Three comparisons were too lenient. With a
  tolerance, `expect_equal()` compares absolute differences if the
  expected value is small, so a wrong value close to 0 could have
  passed. I rewrote them. All results were right, so this had not hidden
  a mistake.

### Your audit of the R files, help files, and vignette

The eighth review covered 20 R files, eight help files, and the
vignette. I tested each of your points on the unchanged code first, and
nearly all of them were right. Most of these problems were already in
1.3.3. They are now bugs 49 to 63. The others are mistakes of mine in
new code, so they are not in the counts above:

| Where | Problem | Now |
|----|----|----|
| [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) | A component was set to zero if its standard deviation was more than 67 million times smaller than the largest weight of any component. | Only components that are as small as rounding error are set to zero |
| [`kcv.svm()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md) | Direct calls with `probability = FALSE` stopped with an error. | They work |
| [`kcv.svm()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md) | Direct calls with class labels that are not numbers gave an unrelated warning. This was not in your audit. | No warning |
| Vignette | The text says that [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md) can be used with the output of Example 4, but `align = TRUE` was missing there. | Added |

In a few places, I came to a different result or chose a different
solution:

- **Scale of components:** You suggested a separate limit for each
  component. I added this, but I kept a much smaller limit across all
  components. Without it, principal components that only contain
  rounding error would be scaled up to a variance of 1. This happens if
  you request more components than the data contain.
- **One feature in
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md):**
  You suggested to skip these models or to reword the warning. I
  reworded it, so the results stay the same.
- **Test sets of different size in
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md):**
  This cannot happen with output from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  because all of its test sets have the same size. The code now handles
  it anyway.
- **Different number of modes in
  [`predict()`](https://rdrr.io/r/stats/predict.html):** This always
  stopped with an error in my tests, so there were no wrong results.
  Only the message was misleading.
- **One observation in a fold:**
  [`kcv.plr()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md)
  now keeps such data as a matrix, as you suggested. However, **glmnet**
  cannot fit a model to one observation. This case still stops, now with
  the message from **glmnet**.
- **Negative values in `lambda`:** **cpfa** did not check these, because
  **glmnet** already rejects them with a clear message. A check was
  added in the twelfth review (bug 68).

These statements in the help files were corrected (bug 62):

- **`cpfa`:** For PCA with an array, `cmode` can be any mode. `cmode` is
  ignored for Parafac2. The outputs `measure` and `descriptive` and the
  names inside `train.weights` were missing. The descriptions of
  `lxdim`, `flattened`, and `targetmod` were not exact.
- **`tunecpfa`:** The number of predictors for RF includes additional
  features and also applies to PCA. The descriptions of the outputs `x`,
  `y`, `xdim`, `train.weights`, `scenters`, and `sscales` were wrong or
  incomplete.
- **`cpm`:** The second part of the output is called `class.eval`.
  Measures can be undefined (NaN). `fbeta` must be greater than zero.
- **`pficpfa`:** Replications with a value equal to
  `safealign.threshold` are also removed. It was not mentioned which
  replications are always kept, how undefined measures are handled, and
  what happens with one feature.
- **`plotcpfa`:** The default of `cmode` and its use with Parafac2 were
  not mentioned. `Dweights` is also `NULL` for models with three modes.
- **`predict.tunecpfa`:** `newdata.z` is required if `z` was used, and
  the number of modes must match.
- **`print.tunecpfa`:** The function returns its input invisibly and
  ignores additional arguments.
- **`simcpfa`:** You can also supply the weights of the classification
  mode. It was not clear which supplied values are returned, which
  values `pf2num` can have, and when `nreps`, `onreps`, and `distC` are
  ignored.
- **References in `cpfa` and `tunecpfa`:** “Corporation, M.” is now
  “Microsoft Corporation”. Friedman (1989) now comes before Friedman
  (2001), which was not in your audit.

How this was checked:

- **Ordinary input:** I ran 36 simulated data sets right before and
  after these changes. They covered Parafac with three and four modes,
  Parafac2, and PCA, each with two classes, three classes, and a numeric
  response. All results from
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  and
  [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)
  are identical, apart from the stored model objects and run times,
  which I did not compare. In the output of
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md),
  16 of 2,322 rows differ, all because of bug 49.
- **Tests:** There are 17 new tests, and many existing ones have more
  checks. To see whether the tests notice mistakes, I undid each change,
  one at a time (111 changes). At first, 98 were noticed. I made the
  tests stricter, and now 108 are. The other three only affect names
  that are never used.

### Your audit of `NAMESPACE`, `DESCRIPTION`, and `ChangeLog`

The tenth review covered these three files. Four of your points were
about `autocpfa()`, which is now a separate package. These were the
others:

| Your point | Result |
|----|----|
| `NAMESPACE`: `%do%` and `%dopar%` are no longer used | Right. They are harmless and were kept at that time (removed in the fourteenth review) |
| `DESCRIPTION`: **withr** may be needed | It is not used anywhere |
| `DESCRIPTION`: The date does not match `ChangeLog` | Fixed. Both said 2026-12-27 after this review. You have since changed the date in `ChangeLog` to 2027-01-27, so they differ again |

- **Other files:** `.Rbuildignore` now also leaves `README.html`,
  `cpfa-logo.png`, and `LICENSE` out of the built package. They stay in
  the folder and on GitHub. This removes one note from `R CMD check`.
  The manual “Writing R Extensions” also asks authors not to install
  another copy of a standard license, because R already contains one.
  The vignette, `inst/CITATION`, `_pkgdown.yml`, and the GitHub workflow
  needed no change.
- **License:** `README.md` and `README.html` said GPL (\>= 3), but
  `DESCRIPTION` says GPL (\>= 2). As you decided, all three now say GPL
  (\>= 2). The link goes to the copy of version 2 on the website of R,
  because gnu.org did not respond. `LICENSE` still contains version 3,
  which GPL (\>= 2) allows.
- **`ChangeLog` for 1.3.3 and earlier:** I have never changed these
  entries. Two lines differ from the commit before 1.4.0 (`ad62cf4`):
  the date of 1.3.3, and the word “package” after “glmnet”. Both were
  already changed in your folder before my first edit.

### Your second audit of the functions and help files

The twelfth review covered most R files and help files. I tested each of
your points on the unchanged code first, and most of them were right.
Problems that were already in 1.3.3 are now bugs 64 to 76. The following
ones are mistakes of mine in new code, so they are not in the counts
above:

| Where | Problem | Now |
|----|----|----|
| [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md) | With `family = "gaussian"` and two observations, an error complained about the number of classes. | Works |
| [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md) | My fix for bug 41 only covered the binomial distribution. | See bug 71 |
| [`kcv.svm()`](https://matthewasisgress.github.io/cpfa/reference/cpfa-internals.md) | The check of SVM probabilities (bug 43) would stop if **e1071** returned missing values. I found no data for which it does, not even in 43 extreme cases. | Missing probabilities count as wrong |

**These points were not bugs:**

- **One component together with `z`** (four files): Nothing stops here.
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  adds the column of zeros whenever `nfac` is 1, also with `z`, so the
  model and new data have the same columns. All functions ran for two
  classes, three classes, and a numeric response, and the predictions
  agree with a direct call to **glmnet**. The change that you suggested
  would cause the error. There is now a test for this.
- **Missing values in `fit.preval`:** There were none in 620 models,
  also with few iterations. **glmnet** fills them in (checked with
  version 5.2).
- **Loadings that are all zero in
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md):**
  The plot is drawn, because
  [`image()`](https://rdrr.io/r/graphics/image.html) accepts limits of 0
  and 0.
- **[`print()`](https://rdrr.io/r/base/print.html) for output from
  1.3.3:** It works. 1.3.3 already stored `family`.
- **Rows of zeros for short texts (Parafac2):** They do not affect the
  model. Its error and all weights stay the same. Rows of averages, on
  the other hand, would change it.
- **Supplied weights with columns that depend on each other
  ([`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md)):**
  They did not cause an error. Only weights as large as 1e308 did, and
  the error is now clear.
- **Your two open questions on
  [`predict()`](https://rdrr.io/r/stats/predict.html) for Parafac2:**
  `object$x` is always a list, also if the input was an array. `const`
  always contains names such as `"nonneg"`, because **multiway**
  translates numeric codes. In both cases, predictions are the same for
  either form of the input.
- **`entropy` with `softmax` for NN, and weights that are scaled twice
  for four modes:** Both are harmless, as you wrote. The second one is
  now simpler.

**In a few places, I came to a different result:**

- **Speed of SVM:** It is now 1.7 to 2.7 times faster with 100 to 400
  observations, and not six times. The labels are the same, but the
  random numbers are not (section 7).
- **[`predict()`](https://rdrr.io/r/stats/predict.html) without new
  data, for models with `z`:** It still needs `newdata.z`, as its help
  file says. You called a change optional.
- **`Amat` with fewer rows than components (Parafac2):** **multiway**
  can fit such data. I added the check because `pf2num` already has the
  same limit.

**These statements in the help files were corrected** (bug 76, or new
help files):

- **`cpfa` and `tunecpfa`:** `alpha` and `lambda` are both selected by
  cross-validation. Before, the text said that the user sets `alpha`.
  The limits of `lambda`, `decay`, `foldid`, and `pcarot` were missing.
  For PCA, `aligned` is always `FALSE`, and elements of `train.weights`
  can be `NULL`. `Cweights` is `NULL` for a list of matrices.
- **`cpm`:** Error, accuracy, and F-score are not averaged over classes.
  `prior` must be valid even if it is ignored. With two factors, the
  confusion matrix keeps their labels.
- **`simcpfa`:** The text now describes `smethod = "eigende"` with your
  own weights, the number of rows in `Amat`, and what happens if a class
  is missing. Arguments that are ignored must still be valid.
- **`predict.tunecpfa`, `pficpfa`, and `plotcpfa`:** The text now
  mentions the warning for `threshold`, the form of the probabilities,
  that importance is not available for PCA, and when `cmode` is ignored.
- **New help file:** `enscpfa` (`nfolds`, and output from earlier
  versions).
- **Author:** All help files now say “Matthew A. Asisgress”. To be
  consistent, I changed the vignette and `inst/CITATION` as well, which
  you did not mention.

**How this was checked:**

- **Ordinary input:** I ran the 36 simulated data sets from the eighth
  review right before and after these changes. Without SVM, all 10,665
  compared values are identical, apart from 99 empty parts (bug 75).
  With SVM, results for classification differ. When SVM uses as many
  random numbers as before, these results are identical as well. The
  random numbers are therefore the only reason.
- **Tests:** There are 14 new tests, and many existing ones have more
  checks. To see whether the tests notice mistakes, I undid the changes,
  one at a time (106 changes). At first, 89 were noticed. I made the
  tests stricter, and now 104 are. The other two never change a result.
- **`R CMD check`:** No errors and no warnings, with all suggested
  packages and without any of them.

### Another review of all files

In the thirteenth review, I read all files of the package again,
compared results with independent calculations, and tried input that is
unusual but valid. This led to bugs 77 to 82, which were already in
1.3.3. The following problems are mistakes of mine in new code, so they
are not in the counts above:

| Where | Problem | Now |
|----|----|----|
| [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md), [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md), and [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md) with a numeric response | SVM stopped with the error `Model is empty!` if `epsilon` was so large that a constant fitted all observations outside of one fold. With .1 and 2 for `epsilon`, this happened in 7 of 10 simulated data sets. It also happened if nearly all values of the response were equal. | The constant is used as the prediction in this fold. Values of `epsilon` that are too large for the whole training set are skipped, and an error says so if all of them are |
| [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md) and [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md) with a numeric response | If nearly all values of the response were equal, random folds could leave only one value. PLR then stopped with an unclear error from **glmnet**. | The other values are spread across the folds. If this does not help, a clear error says so |
| [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md) | It had the same problem as [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) in bug 77. | Corrected in the same way |
| Help file | `cpfa` did not say that output `X` is a list for Parafac2. | Corrected |

Two error messages also have a new hint. They now say that a training
split of
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
can lack a rare class or can have a constant column in `z`, although the
complete data do not. A third message is corrected. For PCA,
[`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
asked you to set `align` to `TRUE`, which does not help. It now says
that it can only be used for Parafac or Parafac2.

**How this was checked:**

- **Ordinary input:** In 120 simulated data sets, results of
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  right before and after these changes are identical in 118. One of the
  other two had stopped with an error before. In the other one, each
  fold contained only one class, because my script used the same seed
  for the classes and the folds.
- **Small data sets with unequal classes:** Of 399 data sets, 295 worked
  before these changes. All of them still work, and 292 give identical
  results. In the other three, a fold contained all observations of a
  class. Of the 104 that stopped, 25 work now. For the other 79, the new
  error explains that a class has too few observations for the folds. I
  also compared the new rule for random folds with a direct count for
  about 5,500 random sets of class sizes. It changed the folds only when
  needed, and it gave an error only when no folds could be used.
- **Independent calculations:** I calculated 916 results of
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md),
  and the functions for performance measures again, either with direct
  calls to the modeling packages or by giving the same data in another
  form. All agree.
- **Unusual input:** I tried extreme values for all tuning parameters,
  data in units from one millionth to one million, other languages and
  number formats, and every form of new data with every kind of model.
  Apart from the problems above, everything worked or gave a clear
  error. One exception is not caused by **cpfa**: **xgboost** stops if R
  is set to use a comma as the decimal mark.
- **Random combinations of options:** I ran
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  with 563 random combinations of its options, followed by
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md),
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md),
  [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md),
  and
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md)
  where they apply. This led to bug 82. Everything else worked or gave a
  clear error. The same is true for 506 combinations of methods and
  settings with only 4 to 20 observations, 306 for
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  and 200 for
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md).
  After bug 82 was fixed, 60 other data sets gave exactly the same
  results for PLR and RDA as before. In 464 further random data sets,
  many of them with extreme observations, all 10,312 predicted class
  probabilities were valid, all labels followed from them, and all 1,725
  performance values agreed with a second calculation.
- **Saved output:** Output from
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  and
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  was saved, loaded in a new R session, and used there. All results are
  the same.
- **Tests:** There are 17 new tests, and 22 existing ones have more
  checks. To see whether the tests notice mistakes, I made 483 random
  small changes to the code, one at a time. At first, 409 were noticed.
  I read the others one by one. For 15 of them, a check was missing, so
  I added checks, and now they are noticed as well. The rest do not
  change results, or only change the look of a plot, progress messages,
  or the exact limit of an input check. I also made all 135 changes of
  this kind that are possible in the lines that are new in this review.
  For four of them, a check was missing and is now added. The other ten
  that are not noticed do not change results.
- **Other language settings:** All tests also pass in R sessions with
  the plain `C` locale and with the Latin-9 encoding.
- **`R CMD check`:** There are no errors and no warnings, with all
  suggested packages and without any of them. One note says that a link
  in `README.md` could not be reached, because the whole website,
  `r-pkg.org`, was down (December 29, 2026).

### Your audit of the whole package folder

The fourteenth review covered the package folder as CRAN would see it. I
tested each of your points first and changed only what was confirmed:

| Your point | Result |
|----|----|
| Six `.DS_Store` files get into the package | Not a problem. `R CMD build` leaves them out by itself: a copy of the folder with seven of them gave a package with none |
| `trace = F` in `kcv.nn.R` | Right. It is now `FALSE` in all three places |
| `\dontrun{}` around examples that can run | Right. All 18 ran without an error, and 16 of them took less than a second. These now run in every check. The long examples of `cpfa` and `pficpfa` are now in `\donttest{}`. The code of the examples is the same as before, apart from `length.out` (see below) |
| Addresses in the vignette and in `README.md` | Partly right. The two badges now use `https`. R’s own check does not object to the address in the vignette. It was written in two ways there, so I made them the same |
| GBM in the vignette can use too many threads | Right, and it was my mistake: the vignette of 1.3.3 did not use GBM. GBM now uses one thread in the whole package, not only in the vignette (section 7) |
| `VignetteBuilder` should only contain **knitr** | Not a problem. The manual “Writing R Extensions” says that both **knitr** and **rmarkdown** are needed there for this type of vignette |
| `%do%` and `%dopar%` are imported but not used | Right, and removed |
| Packages that are part of R are missing in `Imports` | They are not required, but the manual recommends them. They are now listed |
| `exportPattern()` and `import()` are too broad | Kept. R’s check accepts both, and nothing collides at the moment. With fewer exports, code that calls the internal functions directly would stop working |
| [`detectCores()`](https://rdrr.io/r/parallel/detectCores.html) can return `NA` | Right. This is bug 83 |
| New data without observations for PCA in [`predict()`](https://rdrr.io/r/stats/predict.html) | Right. My fix for bug 80 had left out PCA |
| The date in `ChangeLog` is in the future, and other dates differ | Kept. It is your date for the release. `DESCRIPTION` cannot have the same date yet, because R’s check gives a note if it is more than seven days ahead |
| `ChangeLog` has no numbers 5 and 6 | Right. Both entries were removed in your own edit on December 29. They described corrections in [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md) (bug 3) and [`predict()`](https://rdrr.io/r/stats/predict.html) (bugs 4 and 5). At first, I gave these numbers to two of the new entries. Afterwards, you asked me to add both entries back. They are now numbers 48 and 49 |
| `LICENSE` contains version 3 of the GPL | Not a problem. GPL (\>= 2) allows it, and the file is not part of the package |
| `length` instead of `length.out` in [`seq()`](https://rdrr.io/r/base/seq.html) | Harmless. R only mentions it if you switch on a special option. It is now written in full in the code, tests, and help files |
| Two notes from **codetools** | Not a problem. They only appear with a setting that R’s check does not use. R finds the right function in both places |
| Files that are not needed | I removed the empty folder `tests/testthat/_snaps`, which was left by a test run. The others do not get into the package and were kept: `.Rhistory`, `README.html`, `BUGS_AND_CHANGES.html`, `docs/`, `cpfa-logo.png`, and the repeated line in `.gitignore` |

One file that you did not mention would have caused a note. `cpfa-Ex.R`
was created in the main folder on December 29 at 9:20. R makes this file
when it checks examples. Git ignores it, but `R CMD build` would have
put it into the package. `.Rbuildignore` now leaves such files out, and
you can delete it.

**How this was checked:**

- **Same results:** For all six methods, two and three classes, and a
  numeric response, 12,918 results of
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md),
  and
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  are identical right before and after these changes.
- **Threads:** **xgboost** for macOS does not support several threads,
  so I could not measure the difference here. The tests confirm that the
  package asks for one thread in every call.
- **Tests:** There are four new tests, and two existing ones have more
  checks. All six fail with the code from before these changes.
- **`R CMD check`:** There are no errors and no warnings, with all
  suggested packages and without any of them. The note is the same as in
  the thirteenth review, because `r-pkg.org` was still down. All
  examples together, including those in `\donttest{}`, take 28 seconds.

### Another search for bugs

In the fifteenth review, I read all R files again and tested every place
that looked suspicious. This led to bugs 84 to 88 and to one correction
for PLR with a numeric response (see “Mistakes in the first version of
1.4.0”). The other places were correct or already described in the help
files.

- **Random settings:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`pficpfa()`](https://matthewasisgress.github.io/cpfa/reference/pficpfa.md),
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md),
  [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md),
  and
  [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md)
  were run together on 766 random settings. Three stopped, all because
  of bug 88. After the corrections, none of 966 other settings stopped
  or gave results that contradict each other. The last 144 of them used
  the final code.
- **Simulated data:** In 2,827 random calls of
  [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md),
  no label was missing, every class was present, and the data matched
  the component weights plus error.
- **Same results otherwise:** In 75 random settings, all component
  weights, tuning parameters, and splits are identical right before and
  after these changes. So are 4,228 of 4,238 performance measures. The
  other 10 are F-scores that were undefined and are now 0. For
  importance, only values for the F-score changed.
- **Tests:** There are five new tests, and two existing ones have more
  checks. All seven fail with the code from before these changes. One of
  the existing tests had used folds of equal size for a numeric
  response, which hid the difference in the error of PLR.
- **Help files:** The one for
  [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md)
  now says in which order the values of `prior` must be, and that the
  F-score is 0 without true positives. The one for
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  says how errors are averaged.
- **`R CMD check --as-cran`:** The result is the same as before: no
  errors, no warnings, and the note about `r-pkg.org`, with all
  suggested packages and with only the required ones.

### Your third audit of the functions

The sixteenth review covered your list of possible bugs in the
functions. I tested each point first, with the unchanged code and with
1.3.3, and changed only what was confirmed:

| Your point | Result |
|----|----|
| `subsample` and `nrounds` are not sorted | Right. This is bug 89. I checked `lambda` as well, and its order does not matter |
| [`predict()`](https://rdrr.io/r/stats/predict.html) accepts new data for PCA with other modes | Right. Arrays with exchanged modes were accepted as well. This is bug 90 |
| Modes without levels | Right (bug 93). They gave unclear errors, but no wrong results |
| `z` without columns | Not a problem. All functions give the same results as without `z` |
| Complex numbers | Right (bug 92). SVM, RF, and NN even gave results for them |
| Logical values | Not a problem. `TRUE` and `FALSE` give the same results as 1 and 0 |
| `x` in which all values are the same | Right (bug 93). While testing this, I found that RF may never finish (bug 91) |
| `plot.measures` | Right (bug 94) |
| `na.rm = FALSE` in [`boxplot()`](https://rdrr.io/r/graphics/boxplot.html) | Harmless. It has no effect |
| Only one of two arguments that belong together in [`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md) | Right (bug 95) |
| Old error message for PCA with an array | Right. In 1.3.3, it matched the help file. I corrected the help file in 1.4.0, but overlooked the message |
| For a numeric response, SVM is fit twice to all data | Not a problem. The first fit shows whether the model has any support vectors. It takes less than half a millisecond, about 0.3 percent of the time with the default settings |
| `type` in [`predict()`](https://rdrr.io/r/stats/predict.html) for SVM and RF | Harmless. It changes nothing for a numeric response |
| `class(level)[1]` in [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md) | Right. [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md) now accepts the same input as [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) |
| Infinite labels | Right (bug 96). [`ppm()`](https://matthewasisgress.github.io/cpfa/reference/ppm.md) accepted them, too |

Three more mistakes of mine came up:

- **RF:** In 1.3.3, RF stopped with an error if all values of `x` were
  the same. My correction for bug 32 sets features without any variance
  to 0. RF then ran without end in this case.
- **[`predict()`](https://rdrr.io/r/stats/predict.html) for PCA:** Since
  my correction for bug 5, new data are transposed if `cmode` is 2. This
  was also done with a matrix that was supplied instead of an array. For
  a square matrix with observations in rows, predictions were then wrong
  (accuracy of .50 instead of 1), although they were right in 1.3.3.
  Such a matrix now gives an error (bug 90).
- **[`plotcpfa()`](https://matthewasisgress.github.io/cpfa/reference/plotcpfa.md):**
  One of my tests expected that a single argument is ignored, so it
  treated bug 95 as correct.

**How this was checked:**

- **Tests:** There are two new tests, and 11 existing ones have more
  checks. All 13 fail with the code from before these changes. I also
  undid 40 parts of the new code, one at a time. The tests noticed each
  of them.
- **Same results otherwise:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  was run on 75 random settings, and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html), and
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  were run together on 90. All results are identical right before and
  after these changes.
- **Random settings:** Another 122 random settings with the new code
  gave no errors and no results that contradict each other.
- **`R CMD check --as-cran`:** The result is the same as before: no
  errors, no warnings, and the note about `r-pkg.org`, with all
  suggested packages and with only the required ones.

### New data with only zeros

The seventeenth review covered one report:
[`predict()`](https://rdrr.io/r/stats/predict.html) stops if new data
contain only zeros. This was right (bug 97). It happened in 1.3.3 as
well, for Parafac and Parafac2 with three and four modes. While testing
it, I found that
[`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
was affected, too, and that training data with extremely small values
gave unclear errors (bug 98).

**How this was checked:**

- **Tests:** There are three new tests, and an existing one has more
  checks. All four fail with the code from before these changes. I also
  undid 11 parts of the new code, one at a time. The tests noticed each
  of them.
- **Same predictions:** Observations with only zeros or extremely small
  values were predicted alone and together with others. This covered 66
  settings with different shapes, positions of the classification mode,
  constraints, and additional features. All 792 pairs of results agree.
- **Same results otherwise:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  was run on 75 random settings, and
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html), and
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  were run together on 90. All results are identical right before and
  after these changes.
- **`R CMD check --as-cran`:** There are no errors, no warnings, and no
  notes, with all suggested packages and with only the required ones.
  The website `r-pkg.org` can be reached again, so the earlier note is
  gone.

## 9. Noticed but not changed

These are choices for you to make.

- **A habit that CRAN sometimes questions:**
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md)
  uses fixed random seeds unless `seeds` is supplied. 1.3.3 was accepted
  with this.
- **Abnormal fits in averages:** Splits with a `cflag` of 2 still count
  in the averages from
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md).
  Leaving them out would hide how often a model fails, so there is only
  a warning.
- **Parafac2 predictions:**
  [`predict()`](https://rdrr.io/r/stats/predict.html) estimates weights
  for new data from one random start. In simulations, 0.4 percent of
  them (765 of 202,680) ended in a clearly worse solution, up to 11
  standard deviations off. With a non-negative constraint, this almost
  never happened when weights were clearly above zero, but in up to 3
  percent of cases when many were near zero.
  - *Tested solution:* Estimate the weights again once per component,
    each time starting with a large weight for that component, and keep
    the better solution for each observation. With a non-negative
    constraint, no clearly worse solution was left in about 15,000
    simulated predictions, and weights that were already good did not
    change. Prediction took about three times as long.
  - *Why it is not included:* Average accuracy stayed the same, so this
    is not a critical bug, and some existing results would change. It
    matters most if you predict single observations.
- **Class proportions in
  [`simcpfa()`](https://matthewasisgress.github.io/cpfa/reference/simcpfa.md):**
  With the default `smethod = "logistic"`, the simulated classes are
  more equal in size than `props` asks for. For example,
  `props = c(.2, .8)` gives about .24 and .76 on average. With
  `smethod = "eigende"`, the proportions match.
- **Constraints that cannot be met:** Some requests make **multiway**
  run without end, such as non-negative orthogonal weights with more
  components than the mode has levels.
- **RDA with many observations:** The computing time of RDA grows with
  the cube of the number of observations. With 1,000 observations and
  five folds,
  [`tunecpfa()`](https://matthewasisgress.github.io/cpfa/reference/tunecpfa.md)
  needed about 12 seconds for a single setting. PLR, SVM, RF, NN, and
  GBM each needed less than a second for 3,000 observations. This comes
  from the package **rda** and was the same in 1.3.3. RDA is one of the
  default methods for classification, so choose `method` yourself if
  your sample is large.
- **Rare values in `z`:** If a column of `z` has the same value for
  nearly all observations, it can be constant in one of the training
  splits of
  [`cpfa()`](https://matthewasisgress.github.io/cpfa/reference/cpfa.md),
  which then stops. With 60 observations and 20 replications, this
  happened in 6 of 6 calls if one value differed, in 2 of 6 if two did,
  and never with three or more. The error now mentions this cause. The
  column could also be left out of such a split, but then the splits
  would use different features.
- **Package title:** `DESCRIPTION` still says “Classification with
  Parallel Factor Analysis”. You may want to add regression to it.
- **`gamma` of 0 in examples:** Eight more help files use a `gamma` of 0
  for SVM in their examples: `cpfa`, `tunecpfa`, `predict.tunecpfa`,
  `print.tunecpfa`, `plotcpfa`, `pficpfa`, `cpm`, and `cpm.all`. The
  examples run, but SVM ignores the data when 0 is tried.
- **SVM cross-validation error:** For SVM, `kcv.error` still counts the
  labels of the SVM model and not the final labels, which come from the
  weighted probabilities. It is also the lowest error of many settings.
  Both make it too low. In 370 simulated data sets, it was .197, but the
  error for new data was .243. The gap was larger for unequal classes
  (.188 and .271) than for equal classes (.203 and .221).
- **Labels of NN with two classes:** In cross-validation, NN picks the
  class with the larger output. For predictions, it uses the threshold
  of .5. The two outputs do not add up to exactly 1, so the labels can
  differ. In a test, this happened for 1 of 900 labels.
- **SVM within stacking:** With `weights = "stack"`,
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  fits SVM again in each fold and does not check for the problem in
  bug 43. In a simulation, 13 percent of these fits had it, but
  correcting them did not change the performance of the ensembles.

## 10. Files

**New**

| File | Purpose |
|----|----|
| `R/rpm.R`, `R/rpm.all.R` | Regression performance measures |
| `R/famcheck.R` | Checks `y` and `family` in one place |
| `R/methcheck.R` | Checks `method`, and handles RDA for regression |
| `R/signcheck.R` | Parafac2 warning |
| `R/labmatch.R` | Matches factor levels to numeric labels for [`cpm()`](https://matthewasisgress.github.io/cpfa/reference/cpm.md) |
| `R/gridcheck.R` | Checks tuning parameters and other numeric input (bug 55) |
| `R/listcheck.R` | Checks lists of matrices or arrays (bugs 69 and 93) |
| `R/ppm.R`, `R/ppm.all.R` | Probability performance measures |
| `R/enscpfa.R` | Ensembles |
| `R/probhelper.R`, `R/rephelper.R`, `R/fithelper.R`, `R/stackhelper.R`, `R/enshelper.R` | Parts of [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md) and [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md): predict with stored models, collect one split, refit within folds, estimate weights |
| `R/flagcheck.R`, `R/scalehelper.R`, `R/nonnegcheck.R` | Fixes for bugs 32 and 33 |
| `R/costcheck.R` | Warning about RF and RDA next to other methods |
| `R/svmhelper.R`, `R/svmcheck.R` | Fixes for bugs 42 and 43 |
| `R/foldhelper.R` | Random folds that keep enough observations of each class (bug 81) |
| `R/scorehelper.R` | Class probabilities from very large scores (bug 82) |
| `man/rpm.Rd`, `man/rpm.all.Rd`, `man/ppm.Rd`, `man/ppm.all.Rd`, `man/enscpfa.Rd` | Help files |
| `tests/` | Unit tests |
| `BUGS_AND_CHANGES.md` | This document |

**Modified**

- **Code:** `cpfa.R`, `tunecpfa.R`, `predict.tunecpfa.R`,
  `print.tunecpfa.R`, `pficpfa.R`, `imphelper.R`, `plotcpfa.R`,
  `simcpfa.R`, `cpm.R`, `cpm.all.R`, `alignmod.R`, `postalign.R`,
  `cutback.R`, `distdraw.R`, `kcvcheck.R`, `logicheck.R`, and the six
  `kcv.*.R` files, all in `R/`. `NAMESPACE` imports `registerDoSEQ` from
  **foreach**, and no longer `%do%`, `%dopar%`, `layout`, `mtext`, and
  `devAskNewPage`, which were not used.
- **Help files:** all ten existing files in `man/`.
- **Vignette:** `vignettes/cpfa.Rmd` has a new Example 4 with a numeric
  response, a short passage on
  [`ppm.all()`](https://matthewasisgress.github.io/cpfa/reference/ppm.all.md)
  and
  [`enscpfa()`](https://matthewasisgress.github.io/cpfa/reference/enscpfa.md)
  in Example 2, GBM instead of RF in Example 2 (section 5), one
  reference less, the full name of the author, and small corrections
  elsewhere (bugs 31 and 63).
- **Package files:** `ChangeLog` and `DESCRIPTION` are updated for
  version 1.4.0. On December 31, the entries for 1.4.0 in `ChangeLog`
  were grouped by topic and shortened from 61 to 26. Details that only
  matter to developers, such as single invalid inputs and imports that
  were not used, are only in this document. Entries for 1.3.3 and
  earlier did not change. The date is 2026-12-27 in `DESCRIPTION` and
  2027-01-27 in `ChangeLog`, as you set it. Make them the same when you
  release the package, but not earlier: `R CMD check` gives a note if
  the date in `DESCRIPTION` is more than seven days ahead or more than
  31 days old. `inst/CITATION` (2026) and the vignette (December 2026)
  contain a date as well. `inst/CITATION` has the full name of the
  author. `DESCRIPTION` now lists the imported packages that are part of
  R, and requires at least version 1.5.0.2 of **xgboost**. It also
  suggests **testthat** and **CMLS** for the tests, and its text
  mentions regression and ensembles. Your own edits to `ChangeLog` are
  kept. `.Rbuildignore` leaves this document, `README.html`,
  `cpfa-logo.png`, `LICENSE`, and files that end in `-Ex.R` out of the
  package.
- **README:** `README.md` and `README.html` mention regression and
  ensembles, and state the same license as `DESCRIPTION`. The badges in
  `README.md` use `https`.

## Appendix: see the silent bugs in 1.3.3

Run this with version 1.3.3 installed, and then with 1.4.0. It takes
about 10 seconds.

``` r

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

# Bug 32: five components and non-negative weights, for data with two components
set.seed(4)
pos <- function(r, m = 0) matrix(abs(rnorm(2 * r, m)), r)
C <- pos(n, cbind(3 * (y == 1), 0 * (y == 1)))
P <- array(pos(8) %*% t(multiway::krprod(C, pos(8))), c(8, 8, n)) + rnorm(64 * n, sd = .1)
warned <- FALSE
o <- withCallingHandlers(
  cpfa(P, y, model = "parafac", nfac = c(2, 5), nrep = 10, nfolds = 5, method = "PLR",
       family = "binomial", parameters = pars, nstart = 2, verbose = FALSE,
       const = rep("nonneg", 3), seeds = 1:10, type.out = "measures"),
  warning = function(w) {
    if (grepl("abnormally", conditionMessage(w))) warned <<- TRUE
    invokeRestart("muffleWarning")})
show("32. accuracy with 2 and 5 components", round(rowMeans(o$measure[, "acc", ]), 2))
show("32. warning about abnormal fits", warned)
if (warned) {
  bad <- o$cflag[, "fac.5"] == 2
  show("32. accuracy with 5 components, abnormal fits", round(mean(o$measure[2, "acc", bad]), 2))
  show("32. accuracy with 5 components, normal fits", round(mean(o$measure[2, "acc", !bad]), 2))
}

# Bug 33: weights of observation 60, predicted alone or with others
set.seed(2)
t33 <- tunecpfa(X[, , 1:45], y[1:45], model = "parafac", nfac = 2, method = "PLR",
                nfolds = 5, family = "binomial", parameters = pars, nstart = 5,
                const = c("uncons", "uncons", "orthog"), verbose = FALSE)
w33 <- function(ids) {
  round(tail(predict(t33, newdata = X[, , ids], type = "classify.weights")[[1]], 1), 2)
}
show("33. weights of observation 60, with 14 others", w33(46:60))
show("33. weights of observation 60, with 2 others", w33(58:60))

# Bug 34: Parafac2 weights of 20 new observations, predicted one at a time or together
set.seed(10)
s <- abs(cbind(rnorm(n) + 2 * rep(0:1, n / 2), rnorm(n))) + .5
B <- matrix(rnorm(16), 8)
L <- lapply(1:n, function(k) {
  qr.Q(qr(matrix(rnorm(14), 7))) %*% (s[k, ] * t(B)) + rnorm(56, sd = .1)})
t34 <- tunecpfa(L[1:40], factor(rep(0:1, 20)), model = "parafac2", nfac = 3, nfolds = 5,
                method = "PLR", family = "binomial", parameters = pars, nstart = 3,
                const = c("uncons", "uncons", "nonneg"), verbose = FALSE)
w34 <- function(ids) predict(t34, newdata = L[ids], type = "classify.weights")[[1]]
alone <- do.call(rbind, lapply(41:60, w34))
show("34. largest difference, should be 0", round(max(abs(alone - w34(41:60))), 2))

# Bug 36: component weights from three parallel runs with the same seed
cl <- parallel::makeCluster(3)
loaded <- parallel::clusterEvalQ(cl, library(multiway))   # needed in 1.3.3 (bug 14)
runs <- lapply(1:3, function(k) {
  set.seed(1)
  o <- tunecpfa(X, y, model = "parafac", nfac = 1:4, method = c("PLR", "RF"), nfolds = 5,
                family = "binomial", parameters = pars, nstart = 3, verbose = FALSE,
                parallel = TRUE, cl = cl)
  unlist(o$train.weights)})
parallel::stopCluster(cl)
show("36. largest difference, should be 0",
     round(max(abs(runs[[1]] - runs[[2]]), abs(runs[[1]] - runs[[3]])), 2))

# Bug 42: SVM when 20 percent of the observations are in class 1
set.seed(1)
draw <- function(y) rnorm(length(y), mean = 2 * y) %*% t(c(5, -4, 3, 4, -5))
y42 <- rep(c(0, 0, 0, 0, 1), 100)
t42 <- tunecpfa(draw(y42), factor(y42), model = "pca", nfac = 1, method = "SVM", nfolds = 5,
                family = "binomial", parameters = pars, verbose = FALSE)
found <- predict(t42, newdata = draw(rep(1, 2000)), type = "response")[[1]]
show("42. share of class 1 that is found, best possible 0.84", round(mean(found), 2))

# Bug 43: SVM when every fold has the same class proportions
set.seed(1)
y43 <- factor(rep(0:1, 30))
x43 <- cbind(rnorm(60, mean = 1.5 * (y43 == 1)), rnorm(60), rnorm(60))
t43 <- tunecpfa(x43, y43, model = "pca", nfac = 3, method = "SVM", nfolds = 5,
                foldid = rep(1:5, each = 2, length.out = 60), family = "binomial",
                parameters = list(gamma = c(.00001, .1), cost = 1), verbose = FALSE)
wrong <- mean(predict(t43, type = "response")[[1]] != y43)
show("43. CV error, then share of wrong labels", round(c(t43$kcv.error$error.svm, wrong), 2))

# Bug 45: PLR probabilities for new observations
set.seed(1)
y45 <- rep(0:1, 100)
t45 <- tunecpfa(draw(y45), factor(y45), model = "pca", nfac = 1, method = "PLR", nfolds = 5,
                family = "binomial", parameters = list(alpha = c(0, .5, 1)), verbose = FALSE)
p <- predict(t45, newdata = draw(rep(0:1, 1000)), type = "prob")[[1]]
show("45. mean of the larger probability, best possible 0.84", round(mean(pmax(p, 1 - p)), 2))

# Bug 64: simulated labels in which one of three classes is missing
missing64 <- sapply(1:50, function(i) {
  set.seed(i)
  s64 <- simcpfa(arraydim = c(5, 6, 12), nfac = 2, nclass = 3, corresp = c(.3, .3),
                 props = c(.8, .1, .1))
  nlevels(s64$y) < 3
})
show("64. data sets without all classes, of 50", sum(missing64))

# Bug 77: averages over classes when the third class has a weight of 0
known <- factor(c(0, 0, 1, 1), levels = 0:2)
predicted <- factor(c(0, 1, 1, 1), levels = 0:2)
show("77. mean true positive rate, should be 0.75",
     cpm(known, predicted, level = 0:2, prior = c(.5, .5, 0))$class.eval$tpr)

# Bug 78: new data with the same columns in reverse order
set.seed(1)
y78 <- rep(0:1, 100)
x78 <- matrix(rnorm(1200), 200, dimnames = list(NULL, letters[1:6]))
x78[, 1:2] <- 2 * x78[, 1:2] + 3 * y78
t78 <- tunecpfa(x78, factor(y78), model = "pca", nfac = 2, method = "PLR", nfolds = 5,
                family = "binomial", parameters = pars, verbose = FALSE)
acc78 <- function(ids) mean(predict(t78, newdata = x78[, ids], type = "response")[[1]] == y78)
show("78. accuracy, original order and reverse order", round(c(acc78(1:6), acc78(6:1)), 2))

# Bug 82: labels of two observations with extreme values, three classes
set.seed(1)
y82 <- rep(0:2, 20)
x82 <- cbind(y82, 0) + matrix(rnorm(120, sd = .3), 60)
t82 <- tunecpfa(x82, factor(y82), model = "pca", nfac = 1, method = c("PLR", "RDA"),
                nfolds = 5, family = "multinomial", verbose = FALSE,
                parameters = list(alpha = 1, rda.alpha = .5, delta = 0))
new82 <- rbind(c(-1e5, 0), c(1e5, 0))
show("82. labels from PLR, then RDA, should be 0, 2, 0, 2",
     unlist(predict(t82, newdata = new82, type = "response")))

# Bug 84: simulated labels if rounding error affects the sum of 'props'
set.seed(1)
s84 <- simcpfa(arraydim = c(4, 4, 60), nfac = 2, nclass = 3, smethod = "eigende",
               props = c(.7, .2, .1), corresp = c(.3, .3))
show("84. missing labels, should be 0", sum(is.na(s84$y)))

# Bug 85: F-score if every label is wrong
show("85. F-score, should be 0", cpm(c(0, 0, 1, 1), c(1, 1, 0, 0))$class.eval$fs)

# Bug 87: size of the training set for 100 observations and a ratio of .55
set.seed(1)
s87 <- cpfa(matrix(rnorm(500), 100), factor(rep(0:1, 50)), model = "pca", nfac = 1,
            nrep = 1, ratio = .55, nfolds = 3, method = "PLR", family = "binomial",
            parameters = list(alpha = 0), verbose = FALSE)
show("87. training observations, should be 55", length(s87$trainIDs[[1]]))

# Bug 89: selected 'subsample' and 'nrounds' for GBM, with the values in either order
opt89 <- function(s, r) {
  pars$subsample <- s; pars$nrounds <- r
  set.seed(2)
  unlist(tunecpfa(X, y, model = "parafac", nfac = 2, method = "GBM", nfolds = 5,
                  family = "binomial", parameters = pars, nstart = 2,
                  verbose = FALSE)$opt.param[c("subsample", "nrounds")])
}
show("89. selected settings, increasing order", opt89(c(.6, 1), c(1, 2)))
show("89. selected settings, decreasing order", opt89(c(1, .6), c(2, 1)))

# Bug 90: new data for PCA in which the first two modes are exchanged
set.seed(1)
y90 <- rep(0:1, 30)
x90 <- outer(matrix(rnorm(24), 6), 2 * y90 + rnorm(60)) + rnorm(1440)
t90 <- tunecpfa(x90, factor(y90), model = "pca", nfac = 1, method = "PLR", nfolds = 5,
                family = "binomial", parameters = pars, verbose = FALSE)
acc90 <- function(x) mean(predict(t90, newdata = x, type = "response")[[1]] == y90)
show("90. accuracy, original modes", round(acc90(x90), 2))
show("90. accuracy, exchanged modes", round(acc90(aperm(x90, c(2, 1, 3))), 2))
```

| Line | 1.3.3 | 1.4.0 |
|----|----|----|
| 1\. accuracy (PLR, SVM), levels 0, 1 | 0.88, 0.88 | 0.9, 0.9 |
| 1\. accuracy (PLR, SVM), levels 1, 0 | 0.88, 0.12 | error |
| 2\. CV error for NN, 10 folds | 0.2 | 0.2 |
| 2\. CV error for NN, leave-one-out | 0.47 | 0.18 |
| 2\. CV error for SVM, leave-one-out | error | 0.18 |
| 3\. rows of importance results | error | 22 |
| 4\. columns of class probabilities | 1, 2, 0 | 0, 1, 2 |
| 5\. largest difference, should be 0 | 2.59 | 0 |
| 6\. size of confusion matrix, then TPR | 3, 3, NaN | 2, 2, 1 |
| 7\. size of plotted loadings, cmode = 2 | 60, 2 | 64, 2 |
| 8\. selected lambda, given 3, 0.1, 0.01 | 0.01 | 0.01 |
| 8\. selected lambda, given 0.01, 0.1, 3 | 3 | 0.01 |
| 9\. accuracy with a label left out of ‘level’ | 1 | error |
| 32\. accuracy with 2 and 5 components | 0.95, 0.68 | 0.95, 0.68 |
| 32\. warning about abnormal fits | FALSE | TRUE |
| 32\. accuracy with 5 components, abnormal fits | (not available) | 0.53 |
| 32\. accuracy with 5 components, normal fits | (not available) | 0.9 |
| 33\. weights of observation 60, with 14 others | 0.21, 0.1 | 0.54, 0.3 |
| 33\. weights of observation 60, with 2 others | 0.65, -0.05 | 0.54, 0.3 |
| 34\. largest difference, should be 0 | 1.36 | 0.01 |
| 36\. largest difference, should be 0 | about 6 in most runs, sometimes 0 | 0 |
| 42\. share of class 1 that is found, best possible 0.84 | 0.64 | 0.84 |
| 43\. CV error, then share of wrong labels | 0.22, 0.82 | 0.27, 0.18 |
| 45\. mean of the larger probability, best possible 0.84 | 0.61 | 0.85 |
| 64\. data sets without all classes, of 50 | 18 | 0 |
| 77\. mean true positive rate, should be 0.75 | NaN | 0.75 |
| 78\. accuracy, original order and reverse order | 0.88, 0.51 | 0.88, 0.88 |
| 82\. labels from PLR, then RDA, should be 0, 2, 0, 2 | 1, 0, 1, 0 | 0, 2, 0, 2 |
| 84\. missing labels, should be 0 | 1 | 0 |
| 85\. F-score, should be 0 | NaN | 0 |
| 87\. training observations, should be 55 | 56 | 55 |
| 89\. selected settings, increasing order | 1, 1 | 1, 1 |
| 89\. selected settings, decreasing order | 0.6, 2 | 1, 1 |
| 90\. accuracy, original modes | 0.87 | 0.87 |
| 90\. accuracy, exchanged modes | 0.58 | error |
