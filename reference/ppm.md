# Probability Performance Measures

Calculates multiple performance measures for binary or multiclass
classification that are based on predicted class probabilities. Uses
known class labels and evaluates against predicted probabilities
directly, without converting probabilities to predicted class labels.

## Usage

``` r
ppm(x, y, level = NULL, prior = NULL, multi = c("ovr", "ovo"), nbins = 10)
```

## Arguments

- x:

  Known class labels of class numeric, factor, or integer. Cannot
  contain missing or infinite values.

- y:

  Predicted class probabilities. For binary classification, can be a
  numeric vector containing the predicted probability of the positive
  class (i.e., the second class). For binary or multiclass
  classification, can be a matrix or data frame with one row for each
  observation and one column for each class. In this case, each row must
  sum to 1, and columns must be in the order of the classes (see
  argument `level`) unless column names match the class labels. All
  values must be between 0 and 1, inclusive. Cannot contain missing
  values.

- level:

  Optional argument specifying possible class labels in the order of the
  columns of `y`. For cases where `x` does not contain all possible
  classes. Can be of class numeric, integer, or character. Must contain
  one element for each class and must contain every label in `x`. If not
  provided, factor levels are used when `x` is a factor. Otherwise,
  sorted unique values in `x` are used. However, if `x` contains 0 and
  only contains integers of 0 through the number of classes minus one,
  all of these integers are used (e.g., 0, 1, and 2 for three classes
  when `x` only contains 0 and 2).

- prior:

  Optional numeric argument specifying weights for classes. Currently
  only implemented with multiclass problems, where weights are used to
  average AP over classes and, if `multi = "ovr"`, to average AUC over
  classes. A class with a value of 0 is left out of these averages.
  Defaults to `prior = c(rep(1/llev, llev))`, where `llev` is the number
  of classes, providing equal importance across classes.

- multi:

  Character specifying how to calculate AUC for multiclass problems. If
  `multi = "ovr"`, each class is compared to all other classes combined
  (i.e., one versus rest), and AUC is averaged over classes. If
  `multi = "ovo"`, each pair of classes is compared (i.e., one versus
  one), and AUC is averaged over pairs with equal importance, as in Hand
  and Till (2001). Defaults to `"ovr"`. Not used for binary problems.

- nbins:

  Single positive integer specifying the number of bins used to
  calculate expected calibration error. Defaults to 10.

## Details

Function `cpm` evaluates predicted class labels. When labels are
obtained from predicted probabilities, resulting measures depend on a
threshold (e.g., 0.5 for binary classification), and they do not
distinguish a probability of 0.51 from a probability of 0.99. In
contrast, function `ppm` evaluates predicted probabilities and does not
require a threshold.

Multiple evaluation measures are calculated. Measures include: area
under the receiver operating characteristic curve (AUC); average
precision (AP), which summarizes the precision-recall curve; logarithmic
loss (LOGLOSS), also called cross-entropy; Brier score (BRIER), which is
the mean squared error of predicted probabilities; and expected
calibration error (ECE).

Computational details:

AUC = (R - P \* (P + 1) / 2) / (P \* N), where P is the number of
positive cases, N is the number of negative cases, and R is the sum of
the ranks of predicted probabilities for positive cases. Average ranks
are used for ties. AUC is the probability that a randomly selected
positive case has a larger predicted probability than a randomly
selected negative case, with ties counted as one-half (see Fawcett,
2006).

AP = sum((TPR\[k\] - TPR\[k - 1\]) \* PPV\[k\]), where TPR\[k\] and
PPV\[k\] are the true positive rate and the positive predictive value
when the threshold is the k-th largest unique predicted probability, and
where TPR\[0\] = 0. See help file for function `cpm` for TPR and PPV,
and see Davis and Goadrich (2006) for the precision-recall curve.

LOGLOSS = -mean(log(p)), where p is the predicted probability of the
known class. To prevent infinite values, p is set to 1e-15 when smaller
than 1e-15.

BRIER = mean((p - o)^2) for binary classification, where p is the
predicted probability of the positive class, and where o is 1 for
positive cases and 0 for negative cases. For multiclass classification,
squared differences are summed over all classes for each observation,
and then averaged over observations, as in Brier (1950).

ECE = sum((n\[b\] / n) \* abs(mean(o\[b\]) - mean(p\[b\]))), where n is
the number of observations, and where n\[b\] is the number of
observations in bin b after predicted probabilities are divided into
`nbins` bins of equal width (see Naeini et al., 2015). For binary
classification, p and o are defined as they are for BRIER. For
multiclass classification, p is the largest predicted probability for
each observation, and o is 1 when the class with the largest predicted
probability is the known class and 0 otherwise, as in Guo et al. (2017).

For AUC and AP, higher values indicate better performance. For LOGLOSS,
BRIER, and ECE, lower values indicate better performance. AUC, AP, and
ECE are between 0 and 1, inclusive. BRIER is between 0 and 1 for binary
classification, and between 0 and 2 for multiclass classification.
LOGLOSS is 0 or greater. When predicted probabilities are unrelated to
class labels, AUC is expected to be near 0.5, while AP is expected to be
near the proportion of positive cases. AUC and AP depend only on the
order of predicted probabilities. LOGLOSS and BRIER depend on the values
of predicted probabilities. ECE only describes whether predicted
probabilities match observed proportions; it does not describe whether
classes can be distinguished, and it depends on `nbins`.

AUC is NaN when `x` does not contain at least one positive case and one
negative case, and AP is NaN when `x` does not contain at least one
positive case. For multiclass classification, both are NaN when a class
is missing from `x`. LOGLOSS, BRIER, and ECE are always available.

Note that functions `tunecpfa` and `cpfa` weight observations to account
for class imbalance (see argument `prior` in the help file for function
`tunecpfa`). When classes are not of equal size, predicted probabilities
for smaller classes tend to be larger than observed proportions as a
result. This affects LOGLOSS, BRIER, and ECE more than AUC and AP. As
such, compare these measures across methods with care.

## Value

Returns a data frame with one row and the following performance
measures:

- auc:

  Area under the receiver operating characteristic curve (AUC).

- ap:

  Average precision (AP).

- logloss:

  Logarithmic loss (LOGLOSS). Also called cross-entropy.

- brier:

  Brier score (BRIER).

- ece:

  Expected calibration error (ECE).

## References

Brier, G. W. (1950). Verification of forecasts expressed in terms of
probability. Monthly Weather Review, 78(1), 1-3.

Davis, J. and Goadrich, M. (2006). The relationship between
Precision-Recall and ROC curves. Proceedings of the 23rd International
Conference on Machine Learning, 233-240.

Fawcett, T. (2006). An introduction to ROC analysis. Pattern Recognition
Letters, 27(8), 861-874.

Guo, C., Pleiss, G., Sun, Y., and Weinberger, K. Q. (2017). On
calibration of modern neural networks. Proceedings of the 34th
International Conference on Machine Learning, 1321-1330.

Hand, D. J. and Till, R. J. (2001). A simple generalisation of the area
under the ROC curve for multiple class classification problems. Machine
Learning, 45(2), 171-186.

Naeini, M. P., Cooper, G. F., and Hauskrecht, M. (2015). Obtaining well
calibrated probabilities using Bayesian binning. Proceedings of the AAAI
Conference on Artificial Intelligence, 29(1), 2901-2907.

## Author

Matthew A. Asisgress \<mattgress@protonmail.ch\>

## Examples

``` r
# define known class labels and predicted probabilities of the positive class
known <- c(0, 0, 0, 1, 1, 1)
prob <- c(0.1, 0.4, 0.6, 0.3, 0.8, 0.9)

# calculate performance measures for predicted probabilities
ppm(x = known, y = prob)
#>         auc        ap   logloss     brier  ece
#> 1 0.7777778 0.8666667 0.5108256 0.1783333 0.35

# define known class labels and predicted probabilities for three classes
known <- c(0, 0, 1, 1, 2, 2)
prob <- rbind(c(0.7, 0.2, 0.1), c(0.4, 0.5, 0.1), c(0.2, 0.6, 0.2), 
              c(0.1, 0.8, 0.1), c(0.3, 0.3, 0.4), c(0.1, 0.2, 0.7))

# calculate performance measures, comparing pairs of classes for AUC
ppm(x = known, y = prob, multi = "ovo")
#>   auc ap   logloss brier       ece
#> 1   1  1 0.5466501  0.29 0.3833333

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
method <- c("PLR", "SVM")
family <- "binomial"
parameters <- list(alpha = alpha, gamma = gamma, cost = cost)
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

# predict class probabilities
predict.probs <- predict(object = tune.object, newdata = data$X[, , 81:100], 
                         type = "prob")

# calculate performance measures for predicted class probabilities
evalmeasure <- ppm(x = data$y[81:100], y = predict.probs[[1]])

# print performance measures
evalmeasure
#>         auc        ap   logloss      brier       ece
#> 1 0.9761905 0.9901361 0.2747567 0.08431943 0.1942647
```
