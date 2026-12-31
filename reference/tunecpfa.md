# Tuning for Classification with Parallel Factor Analysis

Fits Richard A. Harshman's Parallel Factor Analysis-1 (Parafac) model or
Parallel Factor Analysis-2 (Parafac2) model to a three-way or four-way
data array. Also fits a principal component analysis model (PCA) to a
two-way matrix. Allows for different constraint options on multiple
tensor modes. For PCA, allows for either an unrotated or varimax rotated
solution. Uses component weights from a single mode of the model as
predictors to tune parameters for one or more classification or
regression methods via a k-fold cross-validation procedure. Allows for
additional features to be included. Supports binary classification,
multiclass classification, and regression for a numeric response.

## Usage

``` r
tunecpfa(x, y, z = NULL, model = c("parafac", "parafac2", "pca"), nfac = 1, 
         nfolds = 10, method = c("PLR", "SVM", "RF", "NN", "RDA", "GBM"), 
         family = c("binomial", "multinomial", "gaussian"), parameters = list(), 
         foldid = NULL, prior = NULL, cmode = NULL, parallel = FALSE, 
         cl = NULL, verbose = TRUE, compscale = TRUE, 
         pcarot = c("unrotated", "varimax"), ...)
```

## Arguments

- x:

  A three-way or four-way data array. For Parafac2, can be a list where
  each element is a matrix or three-way array. Array or list must
  contain only real numbers, which cannot all be the same. See note
  below. For PCA, can be a two-way matrix, a three-way array, or a
  four-way array. If a three-way or four-way array for PCA, array is
  unfolded across all modes except the classification mode.

- y:

  For classification, a factor containing at least two unique class
  labels. Levels must be sequential integers in increasing order
  starting from 0 (i.e., 0 and 1 for the binary case, and 0, 1, 2, ...,
  for the multiclass case). For the binary case, 0 is the negative class
  and 1 is the positive class. For regression, a numeric vector with
  non-zero variance. Cannot contain missing values.

- z:

  A matrix containing additional features for classification or
  regression. Must have number of rows equal to the length of `y`.

- model:

  Character designating the component model to use, including:
  `model = "parafac"` to fit the Parafac model, `model = "parafac2"` to
  fit the Parafac2 model, or `model = "pca"` to fit the PCA model. One
  must be provided.

- nfac:

  Vector containing integers that specify the number of components for
  each component model to fit. Default is `nfac = 1`.

- nfolds:

  Numeric value specifying the number of folds for k-fold
  cross-validation. Must be 2 or greater. Default is `nfolds = 10`.

- method:

  Character vector indicating classification methods to use. Possible
  methods include penalized logistic regression (PLR); support vector
  machine (SVM); random forest (RF); feed-forward neural network (NN);
  regularized discriminant analysis (RDA); and gradient boosting machine
  (GBM). If none selected, default is to use all methods. For
  classification, a warning is given if RF or RDA is used with any other
  method (see argument `prior`). When `family = "gaussian"`, RDA is not
  available, and default is to use the other five methods. In this case,
  RDA is ignored with a warning if included with other methods.

- family:

  Character value specifying binary classification
  (`family = "binomial"`), multiclass classification
  (`family = "multinomial"`), or regression for a numeric response
  (`family = "gaussian"`). If not provided, input `y` is used to select
  a value, with a warning. A factor with two levels is binary, a factor
  with three or more levels is multiclass, and a numeric vector is
  regression.

- parameters:

  List containing arguments related to classification methods. When
  specified, must contain one or more of the following:

  alpha

  :   Values for penalized logistic regression alpha parameter; default
      is `alpha = seq(0, 1, length.out = 6)`. Must be numeric and
      contain only real numbers between 0 and 1, inclusive.

  lambda

  :   Optional user-supplied lambda sequence for `cv.glmnet` for
      penalized logistic or penalized linear regression. Default is
      NULL. Must be numeric and contain only real numbers greater than
      or equal to 0. Must contain two or more different values when
      `nfolds` is 3 or greater. When `family = "gaussian"`, values apply
      to the standardized response (see Details).

  cost

  :   Values for support vector machine cost parameter; default is
      `cost = c(1, 2, 4, 8, 16, 32, 64)`. Must be numeric and contain
      only real numbers greater than 0.

  gamma

  :   Values for support vector machine gamma parameter; default is
      `gamma = c(0.00001, 0.01, 0.1, 1, 10, 100, 1000)`. Must be numeric
      and greater than or equal to 0.

  epsilon

  :   Values for support vector machine epsilon parameter, which sets
      the width of the zone within which errors are not penalized.
      Expressed in standard deviations of the response; default is
      `epsilon = 0.1`. Must be numeric and greater than or equal to 0.
      Values are skipped if they are so large that a constant fits all
      observations. Only used when `family = "gaussian"`.

  ntree

  :   Values for random forest number of trees parameter; default is
      `ntree = c(100, 200, 400, 600, 800, 1600, 3200)`. Must be numeric
      and contain only integers greater than or equal to 1.

  nodesize

  :   Values for random forest node size parameter; default is
      `nodesize = c(1, 2, 4, 8, 16, 32, 64)`. Must be numeric and
      contain only integers greater than or equal to 1.

  size

  :   Values for neural network size parameter; default is
      `size = c(1, 2, 4, 8, 16, 32, 64)`. Must be numeric and contain
      only integers greater than or equal to 1.

  decay

  :   Values for neural network decay parameter; default is
      `decay = c(0.001, 0.01, 0.1, 1, 2, 4, 8, 16)`. Must be numeric and
      contain only real numbers greater than or equal to 0.

  rda.alpha

  :   Values for regularized discriminant analysis alpha parameter;
      default is `rda.alpha = seq(0, 0.999, length.out = 6)`. Must be
      numeric and contain only real numbers between 0 (inclusive) and 1
      (exclusive).

  delta

  :   Values for regularized discriminant analysis delta parameter;
      default is `delta = c(0, 0.1, 1, 2, 3, 4)`. Must be numeric and
      contain only real numbers greater than or equal to 0.

  eta

  :   Values for gradient boosting machine eta parameter; default is
      `eta = c(0.1, 0.3, 0.5, 0.7, 0.9)`. Must be numeric and contain
      only real numbers greater than 0 and less than 1.

  max.depth

  :   Values for gradient boosting machine max.depth parameter; default
      is `max.depth = c(1, 2, 3, 4)`. Must be numeric and contain only
      integers greater than or equal to 1.

  subsample

  :   Values for gradient boosting machine subsample parameter; default
      is `subsample = c(0.6, 0.7, 0.8, 0.9)`. Must be numeric and
      contain only real numbers greater than 0 and less than or equal to
      1.

  nrounds

  :   Values for gradient boosting machine nrounds parameter; default is
      `nrounds = c(100, 200, 300, 500)`. Must be numeric and contain
      only integers greater than or equal to 1.

- foldid:

  Vector containing fold IDs for k-fold cross-validation. Must be of
  class integer or numeric and contain integers from 1 through the
  number of folds. If not provided, fold IDs are generated randomly for
  observations using integers of 1 through the number of folds `nfolds`.
  For classification, if these IDs would leave too few observations of a
  rare class to fit a model when one fold is left out, the observations
  of each class are spread across folds. For regression, the same
  applies if only one value of the response would be left.

- prior:

  Prior probabilities of class membership. If specified, the
  probabilities should be in the order of the factor levels of input
  `y`. If unspecified, the observed class proportions for input `y` are
  used. Based on `prior`, inverse probability weights are calculated to
  account for class imbalance. Note that RF and RDA ignore `prior` and
  use uniform priors to handle imbalance. As such, do not compare
  performance measures for RF or RDA to those for PLR, SVM, NN, or GBM
  as if all methods share the same cost settings. Must contain only
  positive numbers that sum to one. Ignored with a warning when
  `family = "gaussian"`.

- cmode:

  Integer value of 1, 2, or 3 (or 4 if `x` is a four-way array)
  specifying the mode whose component weights will be predictors for
  classification. Defaults to the last mode of the input array (i.e.,
  defaults to 3 for a three-way array, and to 4 for a four-way array).
  If `model = "parafac2"`, the last mode will be used. If
  `model = "pca"`, and if input `x` is a matrix, defaults to 1.

- parallel:

  Logical indicating if parallel computing should be implemented.
  Defaults to FALSE, which implements sequential computing.

- cl:

  Cluster for parallel computing, which is used when `parallel = TRUE`.
  Note that if `parallel = TRUE` and `cl = NULL`, then the cluster is
  defined as `makeCluster(max(1L, detectCores() - 1L, na.rm = TRUE))`.

- verbose:

  If TRUE, progress is printed.

- compscale:

  Logical indicating whether to scale each column of the estimated
  classification component weights matrix (i.e., the
  features/predictors). If `TRUE`, each column is scaled to have mean
  zero and unit variance. If `FALSE`, no scaling is performed.

- pcarot:

  Character indicating whether to apply a varimax rotation or leave PCA
  loadings unrotated when `model` is set to `pca`. Must be `"unrotated"`
  or `"varimax"`. Ignored when `model` is not `pca`. Defaults to
  `"unrotated"` if not specified.

- ...:

  Additional arguments to be passed to function `parafac` for fitting a
  Parafac model or function `parafac2` for fitting a Parafac2 model.
  Example: can impose different constraints on different modes of the
  input array using the argument `const`. See help file for function
  `parafac` or for function `parafac2` for additional details. For
  Parafac2, consider a non-negative constraint for the last mode (see
  Details).

## Details

After fitting a Parafac or Parafac2 model with the training set using
package **multiway** (see `parafac` or `parafac2` in **multiway** for
details), or after fitting a PCA model using the singular value
decomposition, the estimated classification mode weight matrix is passed
to one or more classification methods. The methods include: penalized
logistic regression (PLR); support vector machine (SVM); random forest
(RF); feed-forward neural network (NN); regularized discriminant
analysis (RDA); and gradient boosting machine (GBM).

Package **glmnet** fits models for PLR. PLR tunes penalty parameter
lambda and elastic net parameter alpha over values that the user can set
(see the help file for function `cv.glmnet` in package **glmnet**). For
SVM, package **e1071** is used with a radial basis kernel. Penalty
parameter cost and radial basis parameter gamma are used (see `svm` in
package **e1071**). Because package **e1071** scales predicted class
probabilities to observed class proportions, these probabilities are
multiplied by inverse probability weights based on `prior` and are then
rescaled to sum to one. For RF, package **randomForest** is used and
implements Breiman's random forest algorithm. The number of predictors
sampled at each node split is set at the default of sqrt(R), where R is
the number of model components plus the number of additional features
from argument `z`. Two tuning parameters allowed are ntree, the number
of trees to be grown, and nodesize, the minimum size of terminal nodes
(see `randomForest` in package **randomForest**). For NN, package
**nnet** fits a single-hidden-layer, feed-forward neural network model.
Penalty parameters size (i.e., number of hidden layer units) and decay
(i.e., weight decay) are used (see **nnet**). For RDA, package **rda**
fits a shrunken centroids regularized discriminant analysis model.
Tuning parameters include rda.alpha, the shrinkage penalty for the
within-class covariance matrix, and delta, the shrinkage penalty of
class centroids towards the overall dataset centroid. For GBM, package
**xgboost** fits a gradient boosting machine model. Four tuning
parameters are allowed: (1) eta, the learning rate; (2) max.depth, the
maximum tree depth; (3) subsample, the fraction of samples per tree; and
(4) nrounds, the number of boosting trees to build.

For all six methods, k-fold cross-validation is implemented to tune
classification parameters where the number of folds is set by argument
`nfolds`. Tuning parameters that minimize misclassification error are
selected, except for PLR, for which alpha and lambda minimize deviance,
weighted by inverse probability weights. For PLR, minimizing
misclassification error tends to select large penalties, such that
predicted class probabilities are too similar across classes. For SVM,
misclassification error is based on class labels from package **e1071**,
which do not depend on predicted class probabilities. Tuning parameters
for SVM are skipped when predicted class probabilities contradict these
class labels, unless this occurs for all tuning parameters.

When `family = "gaussian"`, component weights are used to predict a
numeric response instead of class labels, and all methods except RDA are
available. RDA cannot be used because it requires class labels. PLR fits
a penalized linear regression. SVM fits an epsilon-regression, which
adds the tuning parameter epsilon. RF fits regression trees, where the
number of predictors sampled at each node split is set at the default of
max(floor(R/3), 1). NN uses a linear output unit and minimizes squared
error. GBM also minimizes squared error. For each method, the tuning
parameters that minimize the cross-validated mean squared error are
selected. In this help file, 'classification mode' refers to the mode
whose component weights are predictors, including for regression.

For regression, the response in the training set is standardized to have
mean zero and unit variance before methods are tuned, because SVM and NN
otherwise depend on the units of the response. Predicted values,
cross-validation errors, and performance measures are always returned in
the original units. However, models within `opt.model`, as well as
`lambda` and `epsilon`, are expressed in units of the standardized
response. To obtain coefficients from PLR in the original units,
multiply all coefficients by `yscale`, and then add `ycenter` to the
intercept.

For Parafac2, unless weights for the last mode are constrained, the
signs of all weights for any single level of the last mode can be
reversed without changing the fit of the model (see Helwig, 2013). As a
result, weights can differ in sign across observations for no
substantive reason, which can make them poor predictors. A non-negative
constraint for the last mode removes this ambiguity and is recommended
when weights for that mode can be assumed to be non-negative. For
example, use `const = c("uncons", "uncons", "nonneg")` for a three-way
array. A warning is given when weights for the last mode are not
constrained to be non-negative.

For Parafac and Parafac2, constraints can cause all weights of a
component to become zero. In this case, function `parafac` or `parafac2`
ends before the model has converged, and estimated weights should not be
interpreted. This is more likely when a model has more components than
the data support or when `nstart` is small. A warning is given in this
case, and output `cflag` contains a value of 2. Consider fewer
components, different constraints, or a larger value for `nstart`.

## Value

Returns an object of class `tunecpfa` with the following elements:

- opt.model:

  List containing optimal model for tuned classification methods for
  each component model that was fit.

- opt.param:

  Data frame containing optimal parameters for tuned classification
  methods.

- kcv.error:

  Data frame containing KCV misclassification error for optimal
  parameters for tuned classification methods. Errors are averaged
  across folds, where each fold has the same weight. Errors are not
  weighted by class. If `family = "gaussian"`, contains KCV mean squared
  error, in squared units of `y`.

- est.time:

  Data frame containing times for fitting the component model and for
  tuning classification methods.

- model:

  Character designating the component model that was used, including:
  `model = "parafac"` for the Parafac model, `model = "parafac2"` for
  the Parafac2 model, or `model = "pca"` for the PCA model.

- method:

  Numeric indicating classification methods used. Value of '1' indicates
  'PLR'; value of '2' indicates 'SVM'; value of '3' indicates 'RF';
  value of '4' indicates 'NN'; value of '5' indicates 'RDA'; and value
  of '6' indicates 'GBM'.

- x:

  Two-way matrix, or three-way or four-way data array or list used in
  argument `x`. If `x` was a three-way or four-way array, and if `model`
  was `pca`, returns the flattened two-way matrix. If `x` was a
  three-way or four-way array, and if `model` was `parafac2`, returns a
  list. If `cmode` was used to reshape `x`, returns the reshaped array
  or matrix (see note below).

- y:

  Factor containing class labels used. Note that output `y` is recoded
  such that the input labels of `y` are converted to numeric integers
  from 0 through the number of levels minus one, which are then applied
  as labels for output `y`. If `family = "gaussian"`, numeric vector
  containing the response used.

- z:

  Matrix containing additional features for classification or
  regression.

- Aweights:

  List containing estimated A weights for each component model that was
  fit. For PCA, contains the loadings.

- Bweights:

  List containing estimated B weights for each component model that was
  fit. Null if `model` was `pca`.

- Cweights:

  List containing estimated C weights for each Parafac or Parafac2 model
  that was fit. Null if input argument `x` was a three-way array or a
  list of matrices, or if `model` was `pca`.

- Phi:

  If `model = "parafac2"`, a list containing estimated `Phi` from the
  Parafac2 model. `Phi` is the common cross product matrix shared by all
  levels of the last mode (see help file for function `parafac2` in
  package **multiway** for additional details). NULL if
  `model = "parafac"` or if `model = "pca"`.

- const:

  Constraints used in fitting the Parafac, Parafac2, or PCA model. When
  `model` was `pca`, contains the value used in input `pcarot` to
  indicate whether a rotation was applied to the solution.

- cflag:

  Named vector containing the convergence flag for each Parafac or
  Parafac2 model that was fit. Value of '0' indicates that the model
  converged; value of '1' indicates that the maximum number of
  iterations was reached; and value of '2' indicates that the model
  ended abnormally due to a problem with constraints (see Details). NULL
  if `model` is `pca`.

- cmode:

  Integer value of 1, 2, or 3 (or 4 if `x` is a four-way array)
  specifying mode whose component weights were predictors for
  classification.

- family:

  Character value specifying whether classification was binary
  (`family = "binomial"`) or multiclass (`family = "multinomial"`), or
  whether regression was used (`family = "gaussian"`).

- xdim:

  Numeric vector specifying number of levels for each mode of output
  `x`. If `model = "parafac2"` and if input `x` was a list, the number
  of levels for the first mode is designated as `NA` because the number
  of levels can differ across levels of the last mode. If
  `model = "pca"` and if input `x` was a 3-way or 4-way array, `xdim`
  contains the number of levels of the matrix that is the unfolded
  version of the input array.

- lxdim:

  Integer specifying the number of modes of the output `x`. Identical to
  the number of modes of input `x`, except when input `x` was a 3-way or
  4-way array and when `model` was `pca`. In this case, `lxdim` is 2.

- train.weights:

  List containing classification component weights for each fit Parafac,
  Parafac2, or PCA model, for possibly different numbers of components.
  The weights used to train classifiers. If `z` was provided, additional
  features follow the component weights.

- priorweights:

  List containing three elements based on input `prior`: (1) `weight`,
  inverse probability weights per observation, used to balance classes
  for PLR, NN, and GBM; (2) `frac`, inverse probability weights per
  class, used to balance classes for SVM and to scale its predicted
  class probabilities; and (3) `pricorrect`, uniform priors used to
  balance classes for RF and RDA. NULL if `family = "gaussian"`.

- scenters:

  List containing center of the scale for each Parafac, Parafac2, or PCA
  model that was fit. Note that, for each component and for each feature
  in `z`, estimated classification weights are mean-centered before
  being passed to classification methods. Each list element is `FALSE`
  if argument `compscale = FALSE`.

- sscales:

  List containing standard deviation of the scale for each Parafac,
  Parafac2, or PCA model that was fit. Note that, for each component and
  for each feature in `z`, estimated classification weights are scaled
  to have a variance of 1 before being passed to classification methods.
  Contains `Inf` for a component without variance, whose scaled weights
  are set to 0. Each list element is `FALSE` if argument
  `compscale = FALSE`.

- pcacenter:

  Numeric vector containing centers for each feature used in PCA. NULL
  if `model` is not `pca`.

- ycenter:

  If `family = "gaussian"`, mean of input `y`. Otherwise, NULL.

- yscale:

  If `family = "gaussian"`, standard deviation of input `y`. Otherwise,
  NULL.

- origdim:

  If `model = "pca"`, numeric vector specifying number of levels for
  each mode of input `x` as provided (i.e., before an array was unfolded
  or a matrix was transposed). Function `predict.tunecpfa` uses it to
  check the dimensions of new data. Otherwise, NULL.

## Note

For fitting the Parafac model, if argument `cmode` is not NULL, input
array `x` is reshaped with function `aperm` such that the `cmode`
dimension of `x` is ordered last. Estimated mode A and B (and mode C for
a four-way array) weights that are outputted as `Aweights` and
`Bweights` (and `Cweights`) reflect this permutation. For example, if
`x` is a four-way array and `cmode = 2`, the original input modes 1, 2,
3, and 4 will correspond to output modes 1, 3, 4, 2. Here, output A =
input 1; B = 3, and C = 4 (i.e., the second mode specified by `cmode`
has been moved to the D mode/last mode). For `model = "parafac2"`,
classification mode is assumed to be the last mode (i.e., mode C for
three-way array and mode D for four-way array). For PCA, if argument
`cmode` is not NULL, and if `x` is a 3-way or 4-way array, the array is
reshaped with `aperm` such that the `cmode` dimension of `x` is ordered
first. Then, the array is unfolded into a two-way matrix. If `x` is
already input as a two-way matrix, the matrix is reshaped if `cmode` is
2, such that the matrix is transposed. Note that for PCA, `Aweights`
contains the PCA model loadings.

Applications of this function to real datasets can be explored at the
following repository:
<https://github.com/matthewasisgress/multiway-classification/>.

## Author

Matthew A. Asisgress \<mattgress@protonmail.ch\>

## References

Breiman, L. (2001). Random forests. Machine Learning, 45(1), 5-32.

Chen, T., He, T., Benesty, M., Khotilovich, V., Tang, Y., Cho, H., Chen,
K., Mitchell, R., Cano, I., Zhou, T., Li, M., Xie, J., Lin, M., Geng,
Y., Li, Y., Yuan, J. (2025). xgboost: Extreme gradient boosting. R
Package Version 1.7.9.1.

Cortes, C. and Vapnik, V. (1995). Support-vector networks. Machine
Learning, 20(3), 273-297.

Friedman, J. H. (1989). Regularized discriminant analysis. Journal of
the American Statistical Association, 84(405), 165-175.

Friedman, J. H. (2001). Greedy function approximation: a gradient
boosting machine. Annals of Statistics, 29(5), 1189-1232.

Friedman, J., Hastie, T., and Tibshirani, R. (2010). Regularization
paths for generalized linear models via coordinate descent. Journal of
Statistical Software, 33(1), 1-22.

Gaujoux, R. (2025). doRNG: Generic reproducible parallel backend for
'foreach' loops. R Package Version 1.8.6.2.

Guo, Y., Hastie, T., and Tibshirani, R. (2007). Regularized linear
discriminant analysis and its application in microarrays. Biostatistics,
8(1), 86-100.

Guo, Y., Hastie, T., and Tibshirani, R. (2023). rda: Shrunken centroids
regularized discriminant analysis. R Package Version 1.2-1.

Harshman, R. (1970). Foundations of the PARAFAC procedure: Models and
conditions for an "explanatory" multimodal factor analysis. UCLA Working
Papers in Phonetics, 16, 1-84.

Harshman, R. (1972). PARAFAC2: Mathematical and technical notes. UCLA
Working Papers in Phonetics, 22, 30-44.

Harshman, R. and Lundy, M. (1994). PARAFAC: Parallel factor analysis.
Computational Statistics and Data Analysis, 18, 39-72.

Helwig, N. (2013). The special sign indeterminacy of the direct-fitting
Parafac2 model: Some implications, cautions, and recommendations for
simultaneous component analysis. Psychometrika, 78(4), 725-739.

Helwig, N. (2017). Estimating latent trends in multivariate longitudinal
data via Parafac2 with functional and structural constraints.
Biometrical Journal, 59(4), 783-803.

Helwig, N. (2025). multiway: Component models for multi-way data. R
Package Version 1.0-7.

Liaw, A. and Wiener, M. (2002). Classification and regression by
randomForest. R News 2(3), 18-22.

Meyer, D., Dimitriadou, E., Hornik, K., Weingessel, A., and Leisch, F.
(2024). e1071: Misc functions of the Department of Statistics,
Probability Theory Group (Formerly: E1071), TU Wien. R Package Version
1.7-16.

Microsoft Corporation and Weston, S. (2022). doParallel: foreach
parallel adaptor for the 'parallel' package. R Package Version 1.0.17.

Ripley, B. (1994). Neural networks and related methods for
classification. Journal of the Royal Statistical Society: Series B
(Methodological), 56(3), 409-437.

Venables, W. and Ripley, B. (2002). Modern applied statistics with S.
Fourth Edition. Springer, New York. ISBN 0-387-95457-0.

Zou, H. and Hastie, T. (2005). Regularization and variable selection via
the elastic net. Journal of the Royal Statistical Society: Series B
(Statistical Methodology), 67(2), 301-320.

## Examples

``` r
########## Parafac example with 3-way array and binary response ##########
# set seed and simulate a three-way array connected to a binary response
set.seed(5)

# define list of arguments specifying distributions for A and B weights
techlist <- list(distA = list(dname = "poisson", 
                              lambda = 3),                 # for A weights
                 distB = list(dname = "gamma", shape = 2, 
                              scale = 4))                  # for B weights

# define target correlation matrix for columns of C mode weights matrix
cormat <- matrix(c(1, .6, .6, .6, 1, .6, .6, .6, 1), nrow = 3, ncol = 3)

# simulate a three-way array connected to a response
data <- simcpfa(arraydim = c(11, 12, 100), model = "parafac", nfac = 3, 
                nclass = 2, nreps = 1e2, onreps = 10, corresp = rep(.6, 3), 
                meanpred = rep(2, 3), modes = 3, corrpred = cormat,
                technical = techlist, smethod = "eigende")
                
# initialize
alpha <- seq(0, 1, length.out = 2)
gamma <- c(0, 0.01)
cost <- c(1, 2)
ntree <- c(100, 200)
nodesize <- c(1, 2)
size <- c(1, 2)
decay <- c(0, 1)
rda.alpha <- c(0.1, 0.6)
delta <- c(0.1, 2)
eta <- c(0.3, 0.7)
max.depth <- c(1, 2)
subsample <- c(0.75)
nrounds <- c(100)
method <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM")
family <- "binomial"
parameters <- list(alpha = alpha, gamma = gamma, cost = cost, ntree = ntree,
                   nodesize = nodesize, size = size, decay = decay, 
                   rda.alpha = rda.alpha, delta = delta, eta = eta,
                   max.depth = max.depth, subsample = subsample,
                   nrounds = nrounds)
model <- "parafac"
nfolds <- 3
nstart <- 3

# constrain first mode weights to be orthogonal
const <- c("orthog", "uncons", "uncons")

# fit Parafac models and use third mode to tune classification methods
tune.object <- tunecpfa(x = data$X, y = data$y, z = data$Cmat, model = model, 
                        nfac = 3, nfolds = nfolds, method = method, 
                        family = family, parameters = parameters, 
                        parallel = FALSE, const = const, nstart = nstart)
#> Warning: Input 'method' contains methods with 
#> 
#>               mismatched cost settings, because inverse probability 
#> 
#>               weighting from input 'prior' is not uniform across methods. 
#> 
#>               The following ignore 'prior' and use uniform priors: RF, RDA. The following use weights 
#> 
#>               based on 'prior': PLR, SVM, NN, GBM. Do 
#> 
#>               not compare performance measures between these two sets of 
#> 
#>               methods as if they share the same cost settings.
#> nfac = 3 model = parafac
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======================                                               |  33%
  |                                                                            
  |===============================================                       |  67%
  |                                                                            
  |======================================================================| 100%
#> nfac = 3 method = plr
#> nfac = 3 method = svm
#> nfac = 3 method = rf
#> nfac = 3 method = nn
#> nfac = 3 method = rda
#> nfac = 3 method = gbm

# print tuning object
tune.object
#> Component Models Fit:
#> 3-way PARAFAC with 3 component(s) and constraint(s): orthog-uncons-uncons 
#> 
#> Classification Methods Tuned:
#> PLR 
#> SVM 
#> RF 
#> NN 
#> RDA 
#> GBM 
#> 
#> Number of Additional Features Included:
#> 3 
#> 
#> KCV Misclassification Error (est. time in seconds) 
#>  
#>                by Model and Method: 
#> 
#> PARAFAC with 3 component(s): 
#>   PLR:  Error = 0.1396 (0.033)
#>   SVM:  Error = 0.1396 (0.009)
#>   RF:  Error = 0.1497 (0.046)
#>   NN:  Error = 0.1292 (0.013)
#>   RDA:  Error = 0.1295 (0.046)
#>   GBM:  Error = 0.1396 (0.069)

########## Parafac example with 3-way array and numeric response ##########
# set seed and simulate a three-way array connected to a numeric response
set.seed(5)
data <- simcpfa(arraydim = c(10, 11, 100), model = "parafac", nfac = 2, 
                corresp = rep(.6, 2), modes = 3, 
                corrpred = matrix(c(1, .3, .3, 1), nrow = 2, ncol = 2), 
                family = "gaussian")

# initialize
method <- c("PLR", "SVM")
parameters <- list(alpha = c(0, 0.5, 1), gamma = c(0.01, 0.1), cost = c(1, 4),
                   epsilon = c(0.1, 0.3))

# fit Parafac models and use third mode to tune regression methods
tune.object <- tunecpfa(x = data$X, y = data$y, model = "parafac", nfac = 2, 
                        nfolds = 5, method = method, family = "gaussian", 
                        parameters = parameters, nstart = 5)
#> nfac = 2 model = parafac
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |======================================================================| 100%
#> nfac = 2 method = plr
#> nfac = 2 method = svm

# print tuning object
tune.object
#> Component Models Fit:
#> 3-way PARAFAC with 2 component(s) and constraint(s): uncons-uncons-uncons 
#> 
#> Regression Methods Tuned:
#> PLR 
#> SVM 
#> 
#> KCV Mean Squared Error (est. time in seconds) 
#>  
#>                by Model and Method: 
#> 
#> PARAFAC with 2 component(s): 
#>   PLR:  Error = 0.4283 (0.044)
#>   SVM:  Error = 0.4207 (0.022)
```
