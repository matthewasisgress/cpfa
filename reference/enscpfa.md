# Ensemble Classification and Regression with Parallel Factor Analysis

Combines the classification or regression methods tuned by function
`tunecpfa` or by function `cpfa` into ensembles. For classification,
calculates a weighted average of predicted class probabilities across
methods, and then predicts class labels from averaged probabilities. For
regression, calculates a weighted average of predicted values. Allows
for equal weights, for weights estimated by stacking, or for weights
provided by the user.

## Usage

``` r
enscpfa(object, newdata = NULL, newdata.z = NULL, method = NULL, 
        weights = c("equal", "stack"), nfolds = 10, threshold = NULL, 
        parallel = FALSE, cl = NULL)
```

## Arguments

- object:

  An object of class 'tunecpfa' from function `tunecpfa`, or an object
  of class 'wrapcpfa' from function `cpfa`. Must contain at least two
  models to combine (i.e., two or more methods, or two or more numbers
  of components). For classification, RF and RDA are not combined (see
  argument `method`).

- newdata:

  An optional two-way matrix, three-way array, four-way array, or list
  containing new data to predict. Only used when `object` is of class
  'tunecpfa'. If omitted, the original data are used. See help file for
  function `predict.tunecpfa` for additional details.

- newdata.z:

  An optional two-way matrix containing additional features for new
  data. Only used when `object` is of class 'tunecpfa'. See help file
  for function `predict.tunecpfa` for additional details.

- method:

  Character vector indicating classification or regression methods to
  combine. Possible methods include penalized logistic regression (PLR);
  support vector machine (SVM); feed-forward neural network (NN); and
  gradient boosting machine (GBM). For regression, random forest (RF)
  can also be used. For classification, RF and regularized discriminant
  analysis (RDA) are ignored with a warning, or produce an error when no
  other method is selected (see Details). If none selected, default is
  to use all possible methods in `object`.

- weights:

  Character indicating how methods are weighted. If `weights = "equal"`,
  each method has the same weight. If `weights = "stack"`, weights are
  estimated by k-fold cross-validation using the training set (see
  Details). Alternatively, a numeric matrix of weights with one row for
  each ensemble and one column for each model. Column names must be
  model names, as in the output from this function (e.g., `"fac.2svm"`).
  Weights must be 0 or greater and must sum to 1 for each row. Row
  names, if provided, are used as names of the ensembles. They must be
  unique and must differ from the column names. Defaults to `"equal"`.

- nfolds:

  Numeric value specifying the number of folds for k-fold
  cross-validation when `weights = "stack"`. Must be an integer of 2 or
  greater that is not larger than the number of observations in the
  training set. Defaults to 10.

- threshold:

  For binary classification, value indicating prediction threshold over
  which observations are classified as the positive class. If not
  provided, defaults to 0.5. For multiclass classification or for
  regression, `threshold` is ignored with a warning.

- parallel:

  Logical indicating if parallel computing should be implemented when
  `weights = "stack"`. Defaults to FALSE, which implements sequential
  computing.

- cl:

  Cluster for parallel computing, which is used when `parallel = TRUE`.
  Note that if `parallel = TRUE` and `cl = NULL`, then the cluster is
  defined as `makeCluster(max(1L, detectCores() - 1L, na.rm = TRUE))`.

## Details

Function `enscpfa` uses models that were already tuned. Component models
are not fit again, and tuning parameters are not tuned again. When
`weights` is `"equal"` or `"stack"`, the function creates the following
ensembles: (1) for each number of components, an ensemble of all
methods, when two or more methods can be combined (see argument
`method`); and (2) an ensemble of all methods and all numbers of
components, when `object` contains two or more numbers of components.
When `weights` is a matrix, the function instead creates one ensemble
for each row of `weights`. If this matrix does not have row names,
ensembles are named `ens1`, `ens2`, and so on.

Ensembles for classification do not include RF or RDA. Functions
`tunecpfa` and `cpfa` use inverse probability weights based on input
`prior` to account for class imbalance, but RF and RDA ignore `prior`
and use uniform priors. As such, class probabilities predicted by RF or
RDA do not share the same cost settings as those predicted by other
methods, and they should not be averaged together. For the same reason,
a warning is given when `object` contains SVM and was created by
function `cpfa` with a version of this package before version 1.4.0,
because class probabilities for SVM did not follow `prior` in these
versions. When `weights = "stack"`, any object for classification from
these versions produces an error because it does not contain the inverse
probability weights that are required. For regression, `prior` is not
used, and RF can be included.

For classification, the predicted probability of each class is a
weighted average of the probabilities predicted by each method. For
binary classification, an observation is classified as the positive
class when its averaged probability is greater than `threshold`. For
multiclass classification, the class with the largest averaged
probability is chosen. With equal weights, this ensemble is also known
as the sum rule (see Kittler et al., 1998). For regression, the
predicted value is a weighted average of the values predicted by each
method, in the original units of the response.

When `weights = "stack"`, weights are estimated by stacking (see
Wolpert, 1992, and Breiman, 1996). First, observations in the training
set are randomly assigned to `nfolds` folds, which are balanced by class
for classification. Second, for each fold, each method is fit to
component weights for the other folds, using optimal tuning parameters
from `object`, and is used to predict the fold that was left out. Third,
weights are chosen that minimize the squared error of the averaged
predictions, where weights must be 0 or greater and must sum to 1. For
classification, squared error is the squared difference between
predicted probabilities and known classes, summed over classes, and
observations are weighted to account for class imbalance as in function
`tunecpfa`. Weights are estimated separately for each ensemble.

Equal weights do not require estimation and are often difficult to
improve when methods perform similarly. Weights from stacking can
improve performance when some methods perform much worse than others,
because these methods can receive a weight of 0. However, estimated
weights are less stable when the training set is small.

When `object` is of class 'wrapcpfa', ensembles are created and
evaluated for each train-test split in `object`. When
`weights = "stack"`, only the training set is used to estimate weights.
As such, performance measures for ensembles can be compared to
performance measures for single methods because all are based on the
same test sets.

Results involve random numbers in two cases. First, when
`weights = "stack"`, folds are generated randomly, and some methods use
random numbers when they are fit to these folds (i.e., SVM for
classification, NN, GBM, and RF). Second, when `object` is of class
'tunecpfa' and contains a Parafac2 model, component weights are
estimated with random starting values (see help file for function
`predict.tunecpfa`). To obtain the same results again, use function
`set.seed` beforehand.

## Value

If `object` is of class 'tunecpfa', returns a list with the following
elements:

- response:

  Data frame containing predicted class labels, or predicted values of a
  numeric response, where each column is a model or an ensemble. Models
  are named by number of components and method (e.g., `fac.2svm`).
  Ensembles are named by number of components (e.g., `fac.2ens`), or are
  named `fac.allens` when all numbers of components are combined. When
  input `weights` is a matrix, ensembles are named by its row names.

- prob:

  List containing predicted class probabilities for each model and each
  ensemble. For binary classification, each element is a numeric vector
  containing the predicted probability of the positive class. For
  multiclass classification, each element is a matrix with one column
  for each class. NULL if `family = "gaussian"` was used to create
  `object`.

- weights:

  Matrix containing weights, where each row is an ensemble and each
  column is a model.

If `object` is of class 'wrapcpfa', returns a list with the following
elements:

- descriptive:

  List containing the mean, median, and standard deviation of each
  performance measure across replications, for each model and each
  ensemble. Measures that are NaN or NA in a replication are left out of
  these calculations.

- measure:

  Three-way array containing performance measures. The first mode
  contains models and ensembles, the second mode contains performance
  measures, and the third mode contains replications. For
  classification, contains measures from function `cpm` followed by
  measures from function `ppm`. For regression, contains measures from
  function `rpm`.

- weights:

  Three-way array containing weights, where the third mode contains
  replications.

- response:

  List containing one data frame for each replication with predictions
  for the test set, as described above for `response`.

- prob:

  List containing one list for each replication with predicted class
  probabilities for the test set, as described above for `prob`. NULL if
  `family = "gaussian"` was used to create `object`.

## References

Breiman, L. (1996). Stacked regressions. Machine Learning, 24(1), 49-64.

Kittler, J., Hatef, M., Duin, R. P. W., and Matas, J. (1998). On
combining classifiers. IEEE Transactions on Pattern Analysis and Machine
Intelligence, 20(3), 226-239.

Wolpert, D. H. (1992). Stacked generalization. Neural Networks, 5(2),
241-259.

## Author

Matthew A. Asisgress \<mattgress@protonmail.ch\>

## Examples

``` r
########## PCA example with 2-way matrix and binary response ##########
# set seed and simulate a two-way matrix connected to a binary response
set.seed(5)
data <- simcpfa(arraydim = c(60, 8), model = "pca", nfac = 2, nclass = 2, 
                nreps = 10, onreps = 10, corresp = rep(.6, 2), 
                meanpred = rep(2, 2), modes = 2, 
                corrpred = matrix(c(1, .3, .3, 1), nrow = 2, ncol = 2))

# initialize
method <- c("PLR", "NN")
parameters <- list(alpha = c(0, 1), size = 1, decay = 1)

# fit PCA model and use first mode to tune classification methods
tune.object <- tunecpfa(x = data$X[1:50, ], y = data$y[1:50], model = "pca", 
                        nfac = 2, nfolds = 3, method = method, 
                        family = "binomial", parameters = parameters)
#> nfac = 2 model = pca
#> nfac = 2 method = plr
#> nfac = 2 method = nn

# predict class labels and class probabilities with an equally weighted ensemble
ensemble <- enscpfa(object = tune.object, newdata = data$X[51:60, ])

# calculate performance measures for each method and for the ensemble
ppm.all(x = ensemble$prob, y = data$y[51:60])
#>            auc   ap   logloss     brier       ece
#> fac.2plr 0.875 0.75 0.5561894 0.1900204 0.2769375
#> fac.2nn  0.875 0.75 0.5904954 0.1998769 0.2704103
#> fac.2ens 0.875 0.75 0.5523230 0.1847712 0.3272680

########## Parafac example with 3-way array and binary response ##########
# set seed and simulate a three-way array related to a binary response
set.seed(5)

# define target correlation matrix for columns of C mode weights matrix
cormat <- matrix(c(1, .6, .6, .6, 1, .6, .6, .6, 1), nrow = 3, ncol = 3)

# define list of arguments specifying distributions for A and B weights
techlist <- list(distA = list(dname = "poisson", 
                              lambda = 3),                 # for A weights
                 distB = list(dname = "gamma", shape = 2, 
                              scale = 4))                  # for B weights

# simulate a three-way array connected to a response
data <- simcpfa(arraydim = c(11, 12, 100), model = "parafac", nfac = 3, 
                nclass = 2, nreps = 1e2, onreps = 10, corresp = rep(.6, 3), 
                meanpred = rep(2, 3), modes = 3, corrpred = cormat, 
                technical = techlist, smethod = "eigende")

# initialize
alpha <- seq(0, 1, length.out = 2)
gamma <- c(0.01, 0.1)
cost <- c(1, 2)
size <- c(1, 2)
decay <- c(0, 1)
method <- c("PLR", "SVM", "NN")
family <- "binomial"
parameters <- list(alpha = alpha, gamma = gamma, cost = cost, size = size, 
                   decay = decay)
model <- "parafac"
nfolds <- 3
nstart <- 3

# constrain first mode weights to be orthogonal
const <- c("orthog", "uncons", "uncons")

# fit Parafac models and use third mode to tune classification methods
tune.object <- tunecpfa(x = data$X[, , 1:80], y = data$y[1:80], 
                        model = model, nfac = 3, nfolds = nfolds, 
                        method = method, family = family, 
                        parameters = parameters, parallel = FALSE, 
                        const = const, nstart = nstart)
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
#> nfac = 3 method = nn

# predict class labels and class probabilities with an equally weighted ensemble
ensemble <- enscpfa(object = tune.object, newdata = data$X[, , 81:100])

# calculate performance measures for each method and for the ensemble
cpm.all(x = ensemble$response, y = as.numeric(data$y[81:100]) - 1)$cpms
#>           err  acc       tpr       fpr       tnr       fnr       ppv       npv
#> fac.3plr 0.15 0.85 0.8571429 0.1666667 0.8333333 0.1428571 0.9230769 0.7142857
#> fac.3svm 0.10 0.90 0.8571429 0.0000000 1.0000000 0.1428571 1.0000000 0.7500000
#> fac.3nn  0.15 0.85 0.8571429 0.1666667 0.8333333 0.1428571 0.9230769 0.7142857
#> fac.3ens 0.15 0.85 0.8571429 0.1666667 0.8333333 0.1428571 0.9230769 0.7142857
#>                 fdr       fom        fs
#> fac.3plr 0.07692308 0.2857143 0.8888889
#> fac.3svm 0.00000000 0.2500000 0.9230769
#> fac.3nn  0.07692308 0.2857143 0.8888889
#> fac.3ens 0.07692308 0.2857143 0.8888889
ppm.all(x = ensemble$prob, y = data$y[81:100])
#>                auc        ap   logloss      brier       ece
#> fac.3plr 0.9761905 0.9901361 0.2747567 0.08431943 0.1942647
#> fac.3svm 0.9761905 0.9901361 0.2852360 0.08689016 0.1604368
#> fac.3nn  0.9642857 0.9846415 0.3564356 0.10674422 0.1153558
#> fac.3ens 0.9761905 0.9901361 0.2905278 0.08980151 0.1965384

# fit Parafac model and tune classification methods for multiple train-test
# splits
output <- cpfa(x = data$X, y = data$y, model = model, nfac = 3, 
               nrep = 5, ratio = 0.8, nfolds = nfolds, method = method, 
               family = family, parameters = parameters, 
               type.out = "descriptives", parallel = FALSE, const = const, 
               nstart = nstart)
#> nrep = 1  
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
#> nfac = 3 method = nn
#> nrep = 2  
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
#> nfac = 3 method = nn
#> nrep = 3  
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
#> nfac = 3 method = nn
#> nrep = 4  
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
#> nfac = 3 method = nn
#> nrep = 5  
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
#> nfac = 3 method = nn

# evaluate an ensemble with estimated weights for the same train-test splits
evaluate <- enscpfa(object = output, weights = "stack", nfolds = 5)

# print average performance measures and average weights
round(evaluate$descriptive$mean, 2)
#>           err  acc  tpr  fpr  tnr  fnr  ppv  npv  fdr  fom   fs  auc   ap
#> fac.3plr 0.20 0.80 0.83 0.21 0.79 0.17 0.74 0.86 0.26 0.14 0.77 0.90 0.87
#> fac.3svm 0.19 0.81 0.87 0.21 0.79 0.13 0.74 0.89 0.26 0.11 0.79 0.92 0.91
#> fac.3nn  0.24 0.76 0.77 0.24 0.76 0.23 0.71 0.81 0.29 0.19 0.73 0.83 0.75
#> fac.3ens 0.18 0.82 0.86 0.19 0.81 0.14 0.75 0.88 0.25 0.12 0.80 0.91 0.87
#>          logloss brier  ece
#> fac.3plr    0.42  0.13 0.18
#> fac.3svm    0.41  0.13 0.19
#> fac.3nn     1.62  0.18 0.18
#> fac.3ens    0.43  0.14 0.17
round(apply(evaluate$weights, 1:2, mean), 2)
#>          fac.3plr fac.3svm fac.3nn
#> fac.3ens      0.8     0.09    0.11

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
tune.object <- tunecpfa(x = data$X[, , 1:80], y = data$y[1:80], 
                        model = "parafac", nfac = 1:2, nfolds = 5, 
                        method = method, family = "gaussian", 
                        parameters = parameters, nstart = 5)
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

# predict response with ensembles that have estimated weights
ensemble <- enscpfa(object = tune.object, newdata = data$X[, , 81:100], 
                    weights = "stack", nfolds = 5)

# calculate performance measures for each method and for the ensembles
rpm.all(x = ensemble$response, y = data$y[81:100])
#>                  mse      rmse       mae      mdae       rsq       cor
#> fac.1plr   0.4064962 0.6375705 0.4864567 0.4090046 0.4861173 0.7237702
#> fac.1svm   0.4636833 0.6809429 0.5189158 0.4950652 0.4138227 0.7299901
#> fac.2plr   0.2457065 0.4956879 0.4008117 0.3062360 0.6893837 0.8349314
#> fac.2svm   0.2813517 0.5304260 0.4107613 0.2845848 0.6443219 0.8371652
#> fac.1ens   0.4112398 0.6412798 0.4874931 0.4216862 0.4801205 0.7243886
#> fac.2ens   0.2511261 0.5011249 0.4035640 0.2533451 0.6825323 0.8361425
#> fac.allens 0.2511261 0.5011249 0.4035640 0.2533451 0.6825323 0.8361425
```
