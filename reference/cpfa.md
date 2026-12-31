# Classification with Parallel Factor Analysis

Fits Richard A. Harshman's Parallel Factor Analysis-1 (Parafac) model or
Parallel Factor Analysis-2 (Parafac2) model to a three-way or four-way
data array. Also fits a principal component analysis model (PCA) to a
two-way matrix. Allows for different constraint options on multiple
tensor modes. For PCA, allows for either an unrotated or varimax rotated
solution. Uses component weights from a single mode of the selected
component model as predictors to tune parameters for one or more
classification or regression methods via a k-fold cross-validation
procedure. Allows for additional features to be included. Predicts class
labels for binary or multiclass classification, or predicts a numeric
response for regression. Calculates multiple performance measures across
multiple replications with different train-test splits. Provides
descriptive statistics to pool output across replications.

## Usage

``` r
cpfa(x, y, z = NULL, model = c("parafac", "parafac2", "pca"), nfac = 1, 
     nrep = 5, ratio = 0.8, nfolds = 10, align = FALSE,
     method = c("PLR", "SVM", "RF", "NN", "RDA", "GBM"), 
     family = c("binomial", "multinomial", "gaussian"), parameters = list(), 
     type.out = c("descriptives", "measures"), foldid = NULL, prior = NULL, 
     cmode = NULL, seeds = NULL, plot.out = FALSE, plot.measures = NULL, 
     parallel = FALSE, cl = NULL, verbose = TRUE, compscale = TRUE, 
     pcarot = c("unrotated", "varimax"), light = FALSE, stratify = FALSE, ...)
```

## Arguments

- x:

  A three-way or four-way data array. For Parafac2, can be a list where
  each element is a matrix or three-way array. Array or list must
  contain only real numbers, which cannot all be the same. See note
  below. For PCA, can be a two-way matrix, a three-way array, or a
  four-way array. If a three-way or four-way array is provided for PCA,
  array is unfolded across all modes except the classification mode.
  Note that if a three-way or four-way array for PCA, classification
  mode must be the last mode unless a different mode is specified by
  argument `cmode`.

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

- nrep:

  Number of replications to repeat the procedure. Default is `nrep = 5`.

- ratio:

  Split ratio for dividing data into train and test sets. Default is
  `ratio = 0.8`.

- nfolds:

  Numeric value specifying number of folds for k-fold cross-validation.
  Must be 2 or greater. Default is `nfolds = 10`.

- align:

  Logical value indicating whether to solve the permutation (order)
  indeterminacy for Parafac or Parafac2 models fit across train-test
  splits. Uses Tucker congruence coefficients to compare model weights
  across splits, and uses the Hungarian algorithm to identify the order
  that matches best. Implements the algorithm through the function
  `solve_LSAP` from the **clue** package. Finds the best target model
  among all splits, and aligns other models to that target. Repeats for
  each value in `nfac`. Only performs permutation alignment for `nfac`
  values of 2 or more.

- method:

  Character vector indicating classification methods to use. Possible
  methods include penalized logistic regression (PLR); support vector
  machine (SVM); random forest (RF); feed-forward neural network (NN);
  regularized discriminant analysis (RDA); and gradient boosting machine
  (GBM). If none are selected, default is to use all methods with
  `method = c("PLR", "SVM", "RF", "NN", "RDA", "GBM")`. For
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

- type.out:

  Type of output desired: `type.out = "measures"` returns an array
  containing performance measures for all replications while
  `type.out = "descriptives"` returns the list of descriptive statistics
  calculated across all replications for each performance measure. Both
  options also provide the estimated training weights and classification
  weights. Defaults to `type.out = "descriptives"`.

- foldid:

  List containing, for each replication, a vector of class integer or
  numeric. Should have length equal to 'nrep'. Each list element
  contains fold IDs for k-fold cross-validation, using integers of 1
  through the number of folds `nfolds`. If not provided, fold IDs are
  generated randomly. See help file for function `tunecpfa` for
  additional details.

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
  `model = "pca"`, and if input `x` is a matrix, cmode can be 1 or 2; if
  not provided, defaults to 1. If `model = "pca"`, and if input `x` is a
  3-way or 4-way array, `cmode` can be any mode; if not provided,
  defaults to the last mode.

- seeds:

  Random seeds to be associated with each replication. Default is
  `seeds = 1:nrep`.

- plot.out:

  Logical indicating whether to output one or more box plots of
  performance measures that are plotted across methods and the number of
  components. Defaults to `FALSE`.

- plot.measures:

  Character vector containing values that specify for plotting one or
  more performance measures. Only relevant when `plot.out = TRUE`. For
  classification, should contain one or more of the following 11 labels:
  `c("err", "acc", "tpr", "fpr", "tnr", "fnr", "ppv", "npv", "fdr", "fom", "fs")`.
  For regression, should contain one or more of the following six
  labels: `c("mse", "rmse", "mae", "mdae", "rsq", "cor")`. A box plot
  will be created for each measure that is specified, summarizing output
  across replications. If all values of a measure are missing, no box
  plot is created for that measure. Note that additional information
  about each label is available in the Details section of the help file
  for function `cpm` (for classification) or for function `rpm` (for
  regression). If NULL, defaults to accuracy for classification and to
  root mean squared error for regression.

- parallel:

  Logical indicating if parallel computing should be implemented.
  Defaults to `FALSE`, which implements sequential computing.

- cl:

  Cluster for parallel computing, which is used when `parallel = TRUE`.
  Note that if `parallel = TRUE` and `cl = NULL`, then the cluster is
  defined as `makeCluster(max(1L, detectCores() - 1L, na.rm = TRUE))`.

- verbose:

  Logical indicating whether to print progress. If `TRUE`, progress is
  printed. If `FALSE`, progress is not printed. Defaults to `TRUE`.

- compscale:

  Logical indicating whether to scale each column of the estimated
  classification component weights matrix (i.e., the
  features/predictors). If `TRUE`, each column is scaled to have mean
  zero and unit variance. If `FALSE`, no scaling is performed. Defaults
  to `TRUE`.

- pcarot:

  Character indicating whether to apply a varimax rotation or leave PCA
  loadings unrotated when `model` is set to `pca`. Must be `"unrotated"`
  or `"varimax"`. Ignored when `model` is not `pca`. Defaults to
  `"unrotated"` if not specified.

- light:

  Logical indicating whether to exclude input `x` in the output object
  of class `wrapcpfa`. If `TRUE`, `x` is not included. If `FALSE`, `x`
  is included. Defaults to `FALSE`.

- stratify:

  Logical indicating whether to use stratified random sampling for the
  outer split. If `TRUE`, observations are sampled within each class
  level of `y` to preserve relative class proportions and maintain class
  representation across splits. If `FALSE`, observations are partitioned
  via simple random sampling. Defaults to `FALSE`. Ignored with a
  warning when `family = "gaussian"`.

- ...:

  Additional arguments to be passed to function `parafac` for fitting a
  Parafac model or function `parafac2` for fitting a Parafac2 model.
  Example: can impose different constraints on different modes of the
  input array using the argument `const`. See help file for function
  `parafac` or for function `parafac2` for additional details. For
  Parafac2, consider a non-negative constraint for the last mode (see
  Details).

## Details

Data are split into a training set and a testing set. After fitting a
Parafac or Parafac2 model with the training set using package
**multiway** (see `parafac` or `parafac2` in **multiway** for details),
or after fitting a PCA model using the singular value decomposition, the
estimated classification mode weight matrix is passed to one or more
classification methods. The methods include: penalized logistic
regression (PLR); support vector machine (SVM); random forest (RF);
feed-forward neural network (NN); regularized discriminant analysis
(RDA); and gradient boosting machine (GBM).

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
selected, except for PLR, for which alpha and lambda minimize weighted
deviance. For more details, see the help file for function `tunecpfa`.
Separately, the trained Parafac, Parafac2, or PCA model is used to
predict the classification mode's component weights using the testing
set data. The predicted component weights and the optimized
classification method are then used to predict class labels. Finally,
classification performance measures are calculated. The process is
repeated over a number of replications with different random splits of
the input array and of the class labels at each replication.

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
case, and output `cflag` contains a value of 2 for affected
replications. Consider fewer components, different constraints, or a
larger value for `nstart`.

Classification performance measures are based on predicted class labels.
For performance measures based on predicted class probabilities, see
help file for function `ppm.all`. To combine methods into an ensemble
that is evaluated with the same train-test splits, see help file for
function `enscpfa`.

## Value

Returns an object of class `wrapcpfa` that either `(1)` contains a
three-way array with performance measures for each model and for each
replication, or `(2)` contains a list with matrices with descriptive
statistics for performance measures calculated across all replications.
Specify `type.out = "measures"` to output the array of performance
measures. Specify `type.out = "descriptives"` to output descriptive
statistics across replications. In addition, for either option, the
returned list object includes the following:

- measure:

  If `type.out = "measures"`, a three-way array of performance measures.
  The first mode contains each combination of `nfac` and classification
  or regression method, the second mode contains performance measures,
  and the third mode contains replications. Otherwise, not included.

- descriptive:

  If `type.out = "descriptives"`, a list containing three matrices named
  `mean`, `median`, and `sd`, which are calculated across replications.
  Rows contain each combination of `nfac` and classification or
  regression method, and columns contain performance measures.
  Otherwise, not included.

- predweights:

  List of predicted classification weights for each component model and
  for each replication.

- train.weights:

  List of lists of training weights for each component model and for
  each replication. Contains `Atrain.weights`, `Btrain.weights`,
  `Ctrain.weights`, `Phitrain`, and `Classtrain.weights`, where the last
  contains classification mode weights. For each replication, an element
  is NULL if the model does not provide it (e.g., `Phitrain` when
  `model` is not `"parafac2"`).

- opt.tune:

  List of optimal tuning parameters for classification methods for each
  component model and for each replication.

- opt.model:

  List of optimal models for training classification methods for each
  component model and for each replication. Note that when
  `align = TRUE`, component order in `opt.model` is not changed.

- mean.opt.tune:

  Mean across all replications of optimal tuning parameters for
  classification methods for each model.

- X:

  Two-way matrix, or three-way or four-way data array or list used in
  argument `x`. If `x` was a three-way or four-way array, and if `model`
  was `pca`, returns the flattened two-way matrix. If `x` was a
  three-way or four-way array, and if `model` was `parafac2`, returns a
  list. If argument `light = TRUE`, `X` is returned only as NULL.

- y:

  Vector of class labels, or numeric response, used in input argument
  `y`.

- z:

  Matrix of additional features used in input argument `z`.

- nfac:

  Number of components used to fit each component model.

- model:

  Character designating the component model that was used, including:
  `model = "parafac"` for the Parafac model, `model = "parafac2"` for
  the Parafac2 model, or `model = "pca"` for the PCA model.

- method:

  Classification or regression methods used.

- const:

  Constraints used in fitting the component model. When `model` was
  `pca`, contains the value used in input `pcarot` to indicate whether a
  rotation was applied to the solution.

- cmode:

  Integer value used to specify the mode whose component weights were
  predictors for classification.

- family:

  Character value used to specify binary classification
  (`family = "binomial"`), multiclass classification
  (`family = "multinomial"`), or regression (`family = "gaussian"`).

- lxdim:

  Integer specifying the number of modes of the output `X`. Identical to
  the number of modes of input `x`, except when input `x` was a 3-way or
  4-way array and when `model` was `pca`. In this case, `lxdim` is 2.

- trainIDs:

  List where each element contains the vector of integer IDs that
  specify the rows/observations of the classification mode assigned to
  the train set for a given replication.

- testIDs:

  List where each element contains the vector of integer IDs that
  specify the rows/observations of the classification mode assigned to
  the test set for a given replication.

- flattened:

  Logical indicating whether input `x` was flattened into a two-way
  matrix. TRUE when `model` was `pca` and input `x` was a 3-way or 4-way
  array, and FALSE when `model` was `pca` and input `x` was a two-way
  matrix. NULL when `model` was `parafac` or `parafac2`.

- targetmod:

  If argument `align = TRUE`, a vector containing the identified target
  Parafac or Parafac2 model (split), for each `nfac` value greater than
  one, to which all other models were aligned. If `nfac` is 1, NA is
  returned. If `align = FALSE`, returns NULL instead of a vector.

- changeorders:

  List of length equal to the length of input `nfac`. Each element
  contains a matrix whose first column contains integers indicating the
  split/model that was aligned (excludes the integer indicating the
  target split/model). Thus, for `nrep` splits, each matrix has
  `nrep - 1` rows. Subsequent columns contain the order identified by
  the Hungarian algorithm to match a given model to the target. Thus,
  for any given `nfac` value, each matrix has `nfac + 1` columns. If
  `nfac` is 1, returns NULL instead of a matrix. If `align = FALSE`,
  returns NULL instead of a list.

- tccb:

  List of length equal to the length of input `nfac`. Each element
  contains a matrix whose first column contains integers indicating the
  split/model that was aligned (excludes the integer indicating the
  target split/model). Thus, for `nrep` splits, each matrix has
  `nrep - 1` rows. Subsequent columns contain Tucker congruence
  coefficients between a given split/model and the target model for each
  component for the B mode (second mode) weights. Thus, for any given
  `nfac` value, each matrix has `nfac + 1` columns. If `nfac` is 1,
  returns NULL instead of a matrix. If `align = FALSE`, returns NULL
  instead of a list.

- aligned:

  Logical indicating whether components were aligned across
  replications. Equal to input `align`, except when `model = "pca"`. In
  this case, alignment is not implemented, and `aligned` is always
  FALSE.

- ycenter:

  If `family = "gaussian"`, a numeric vector containing, for each
  replication, the mean of the response in the training set. Otherwise,
  NULL.

- yscale:

  If `family = "gaussian"`, a numeric vector containing, for each
  replication, the standard deviation of the response in the training
  set. Otherwise, NULL.

- priorweights:

  List where each element contains class weights used in a given
  replication (see output `priorweights` in the help file for function
  `tunecpfa`). NULL if `family = "gaussian"`.

- cflag:

  Matrix containing the convergence flag for each Parafac or Parafac2
  model, where rows contain replications and columns contain values of
  `nfac`. Value of '0' indicates that the model converged; value of '1'
  indicates that the maximum number of iterations was reached; and value
  of '2' indicates that the model ended abnormally due to a problem with
  constraints (see Details). NULL if `model` is `pca`.

## Note

For Parafac, if argument `cmode` is not NULL, input array `x` is
reshaped with function `aperm` such that the `cmode` dimension of `x` is
ordered last. Estimated mode A and B (and mode C for a four-way array)
weights that are outputted within `train.weights` as `Atrain.weights`
and `Btrain.weights` (and `Ctrain.weights`) reflect this permutation.
For example, if `x` is a four-way array and `cmode = 2`, the original
input modes 1, 2, 3, and 4 will correspond to output modes 1, 3, 4, 2.
Here, output A = input 1; B = 3, and C = 4 (i.e., the second mode
specified by `cmode` has been moved to the D mode/last mode). For
`model = "parafac2"`, classification mode is assumed to be the last mode
(i.e., mode C for three-way array and mode D for four-way array), and
`cmode` is ignored with a warning. For PCA, if argument `cmode` is not
NULL, and if `x` is a 3-way or 4-way array, the array is reshaped with
`aperm` such that the `cmode` dimension of `x` is ordered first. Then,
the array is unfolded into a two-way matrix. If `x` is already input as
a two-way matrix, the matrix is reshaped if `cmode` is 2, such that the
matrix is transposed. Note that for PCA, `Atrain.weights` contains the
PCA model loadings.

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

Hornik, K. (2005). A CLUE for CLUster ensembles. Journal of Statistical
Software, 14, 1-25.

Hornik, K. (2026). clue: Cluster ensembles. R Package Version 0.3-68.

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
########## Parafac2 example with 4-way array and multiclass response ##########
# \donttest{
# this example takes longer than five seconds
# set seed
set.seed(5)

# define list of arguments specifying distributions for A and G weights
techlist <- list(distA = list(dname = "poisson", 
                              lambda = 3),                 # for A weights
                 distG = list(dname = "gamma", shape = 2, 
                              scale = 4))                  # for G weights

# define target correlation matrix for columns of D mode weights matrix
cormat <- matrix(c(1, .6, .6, .6, 1, .6, .6, .6, 1), nrow = 3, ncol = 3)

# simulate a four-way ragged array connected to a response
data <- simcpfa(arraydim = c(10, 11, 12, 100), model = "parafac2", nfac = 3, 
                nclass = 3, nreps = 1e2, onreps = 10, corresp = rep(.6, 3), 
                meanpred = rep(2, 3), modes = 4, corrpred = cormat,
                technical = techlist, smethod = "eigende")
#> Warning: Input 'pf2num' was NULL. 'pf2num' was set 
#>  
#>                   to 'rep(c(nfac + 1, nfac + 2, nfac + 3), 
#>  
#>                   length.out = arraydim[modes])'.

# initialize
alpha <- seq(0, 1, length.out = 20)
gamma <- c(0, 1)
cost <- c(0.1, 5)
ntree <- c(200, 300)
nodesize <- c(1, 2)
size <- c(1, 2)
decay <- c(0, 1)
rda.alpha <- seq(0.1, 0.9, length.out = 2)
delta <- c(0.1, 2)
eta <- c(0.3, 0.7)
max.depth <- c(1, 2)
subsample <- c(0.75)
nrounds <- c(100)
method <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM")
family <- "multinomial"
parameters <- list(alpha = alpha, gamma = gamma, cost = cost, ntree = ntree,
                   nodesize = nodesize, size = size, decay = decay, 
                   rda.alpha = rda.alpha, delta = delta, eta = eta,
                   max.depth = max.depth, subsample = subsample,
                   nrounds = nrounds)
model <- "parafac2"
nfolds <- 10
nstart <- 10

# constrain first mode weights to be orthogonal, fourth mode to be nonnegative
const <- c("orthog", "uncons", "uncons", "nonneg")

# fit Parafac2 model and use fourth mode weights to tune classification
# methods, to predict class labels, and to return classification 
# performance measures pooled across multiple train-test splits
output <- cpfa(x = data$X, y = data$y, model = model, nfac = 3, 
               nrep = 5, ratio = 0.9, nfolds = nfolds, method = method, 
               family = family, parameters = parameters, 
               type.out = "descriptives", seeds = NULL, plot.out = TRUE, 
               parallel = FALSE, const = const, nstart = nstart)
#> nrep = 1  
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
#> nfac = 3 model = parafac2
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======                                                               |  10%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |=====================                                                 |  30%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |=================================================                     |  70%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |===============================================================       |  90%
  |                                                                            
  |======================================================================| 100%
#> nfac = 3 method = plr
#> nfac = 3 method = svm
#> nfac = 3 method = rf
#> nfac = 3 method = nn
#> nfac = 3 method = rda
#> nfac = 3 method = gbm
#> nrep = 2  
#> nfac = 3 model = parafac2
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======                                                               |  10%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |=====================                                                 |  30%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |=================================================                     |  70%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |===============================================================       |  90%
  |                                                                            
  |======================================================================| 100%
#> nfac = 3 method = plr
#> nfac = 3 method = svm
#> nfac = 3 method = rf
#> nfac = 3 method = nn
#> nfac = 3 method = rda
#> nfac = 3 method = gbm
#> nrep = 3  
#> nfac = 3 model = parafac2
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======                                                               |  10%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |=====================                                                 |  30%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |=================================================                     |  70%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |===============================================================       |  90%
  |                                                                            
  |======================================================================| 100%
#> nfac = 3 method = plr
#> nfac = 3 method = svm
#> nfac = 3 method = rf
#> nfac = 3 method = nn
#> nfac = 3 method = rda
#> nfac = 3 method = gbm
#> nrep = 4  
#> nfac = 3 model = parafac2
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======                                                               |  10%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |=====================                                                 |  30%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |=================================================                     |  70%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |===============================================================       |  90%
  |                                                                            
  |======================================================================| 100%
#> nfac = 3 method = plr
#> nfac = 3 method = svm
#> nfac = 3 method = rf
#> nfac = 3 method = nn
#> nfac = 3 method = rda
#> nfac = 3 method = gbm
#> nrep = 5  
#> nfac = 3 model = parafac2
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======                                                               |  10%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |=====================                                                 |  30%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |=================================================                     |  70%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |===============================================================       |  90%
  |                                                                            
  |======================================================================| 100%
#> nfac = 3 method = plr
#> nfac = 3 method = svm
#> nfac = 3 method = rf
#> nfac = 3 method = nn
#> nfac = 3 method = rda
#> nfac = 3 method = gbm


# print performance measure means across train-test splits
output$descriptive$mean
#>           err  acc       tpr       fpr       tnr       fnr       ppv       npv
#> fac.3plr 0.42 0.58 0.6507937 0.2014550 0.7985450 0.3492063 0.6066667 0.7953175
#> fac.3svm 0.54 0.46 0.5412698 0.2547619 0.7452381 0.4587302 0.5000000 0.7515873
#> fac.3rf  0.36 0.64 0.6952381 0.1826720 0.8173280 0.3047619 0.6688889 0.8115873
#> fac.3nn  0.40 0.60 0.6492063 0.1900794 0.8099206 0.3507937 0.6166667 0.7963492
#> fac.3rda 0.48 0.52 0.5896825 0.2276455 0.7723545 0.4103175 0.5266667 0.7771429
#> fac.3gbm 0.42 0.58 0.6269841 0.2181217 0.7818783 0.3730159 0.6166667 0.7727249
#>                fdr       fom        fs
#> fac.3plr 0.3933333 0.2046825 0.6225345
#> fac.3svm 0.5000000 0.2484127 0.5139125
#> fac.3rf  0.3311111 0.1884127 0.6790665
#> fac.3nn  0.3833333 0.2036508 0.6283423
#> fac.3rda 0.4733333 0.2228571 0.5516926
#> fac.3gbm 0.3833333 0.2272751 0.6180744
# }

########## Parafac example with 3-way array and numeric response ##########
# set seed
set.seed(5)

# define target correlation matrix for columns of C mode weights matrix
cormat <- matrix(c(1, .3, .3, 1), nrow = 2, ncol = 2)

# simulate a three-way array connected to a numeric response
data <- simcpfa(arraydim = c(10, 11, 100), model = "parafac", nfac = 2, 
                corresp = rep(.6, 2), modes = 3, corrpred = cormat, 
                family = "gaussian")

# initialize
alpha <- seq(0, 1, length.out = 6)
gamma <- c(0.01, 0.1)
cost <- c(1, 4)
epsilon <- c(0.1, 0.3)
method <- c("PLR", "SVM")
parameters <- list(alpha = alpha, gamma = gamma, cost = cost, 
                   epsilon = epsilon)

# fit Parafac models and use third mode weights to tune regression methods, to 
# predict the response, and to return performance measures pooled across 
# multiple train-test splits
output <- cpfa(x = data$X, y = data$y, model = "parafac", nfac = 1:2, 
               nrep = 5, ratio = 0.8, nfolds = 5, method = method, 
               family = "gaussian", parameters = parameters, 
               type.out = "descriptives", parallel = FALSE, nstart = 5)
#> nrep = 1  
#> nfac = 1 model = parafac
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
#> nfac = 1 method = plr
#> nfac = 1 method = svm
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
#> nrep = 2  
#> nfac = 1 model = parafac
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
#> nfac = 1 method = plr
#> nfac = 1 method = svm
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
#> nrep = 3  
#> nfac = 1 model = parafac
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
#> nfac = 1 method = plr
#> nfac = 1 method = svm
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
#> nrep = 4  
#> nfac = 1 model = parafac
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
#> nfac = 1 method = plr
#> nfac = 1 method = svm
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
#> nrep = 5  
#> nfac = 1 model = parafac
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
#> nfac = 1 method = plr
#> nfac = 1 method = svm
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

# print performance measure means across train-test splits
output$descriptive$mean
#>                mse      rmse       mae      mdae       rsq       cor
#> fac.1plr 0.7472249 0.8579079 0.6542153 0.5362792 0.3524410 0.6086211
#> fac.1svm 0.8141134 0.8947555 0.6837643 0.5406401 0.2984038 0.5701876
#> fac.2plr 0.4977714 0.7017545 0.5536587 0.4650990 0.5593484 0.7701141
#> fac.2svm 0.6002224 0.7658513 0.6036614 0.4680414 0.4818076 0.7223967
```
