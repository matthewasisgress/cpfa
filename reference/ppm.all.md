# Wrapper for Calculating Probability Performance Measures

Applies function `ppm` to multiple sets of predicted class
probabilities. Each set of predicted probabilities is evaluated against
the same set of known labels. Works with output from function
`predict.tunecpfa` when `type = "prob"`, or with output from function
`cpfa`, and calculates probability performance measures for multiple
classifiers or numbers of components.

## Usage

``` r
ppm.all(x, y = NULL, ...)
```

## Arguments

- x:

  A list where each element contains a set of predicted class
  probabilities, such as output from function `predict.tunecpfa` when
  `type = "prob"`. See argument `y` in the help file for function `ppm`
  for allowed elements. Names, if provided, must be unique. For binary
  classification, can also be a data frame where each column contains
  predicted probabilities of the positive class. Alternatively, an
  object of class 'wrapcpfa' from function `cpfa`.

- y:

  Known class labels of class numeric, factor, or integer. Ignored when
  `x` is of class 'wrapcpfa', because known class labels in `x` are
  used.

- ...:

  Additional arguments passed to function `ppm` for calculating
  probability performance measures. Argument `level` is ignored with a
  warning when `x` is of class 'wrapcpfa', because class labels in `x`
  are used.

## Details

Wrapper function that applies function `ppm` to multiple sets of
predicted class probabilities and one set of known class labels. Note
that, as for function `cpm.all`, known class labels are provided in
argument `y`. See help file for function `ppm` for additional details.

When `x` is of class 'wrapcpfa', the classification models stored in `x`
are used to predict class probabilities for the test set of each
replication. Models are not fit again. As such, probability performance
measures are calculated for the same train-test splits as the
classification performance measures in `x`. Note that methods can differ
in how they account for class imbalance (see argument `prior` in the
help file for function `cpfa`). A warning is given when `x` contains SVM
and was created with a version of this package before version 1.4.0,
because class probabilities for SVM did not follow `prior` in these
versions. An error is given when `family = "gaussian"` was used in
function `cpfa`, because class probabilities are not available for a
numeric response.

## Value

Returns a data frame containing probability performance measures where
each row contains measures for one element of input `x`. See help file
for function `ppm` for a description of each measure.

If `x` is of class 'wrapcpfa', returns a list with the following
elements instead:

- mean:

  Mean of each measure across replications. A matrix where rows contain
  combinations of number of components and classification method, and
  where columns contain measures.

- median:

  Median of each measure across replications.

- sd:

  Standard deviation of each measure across replications.

- measure:

  Three-way array containing all measures, where the third mode contains
  replications. Measures that are NaN in a replication are left out of
  `mean`, `median`, and `sd`.

## References

See help file for function `ppm` for a list of references.

## Author

Matthew A. Asisgress \<mattgress@protonmail.ch\>

## Examples

``` r
# define known class labels and two sets of predicted probabilities
known <- c(0, 0, 0, 1, 1, 1)
prob <- data.frame(model1 = c(0.1, 0.4, 0.6, 0.3, 0.8, 0.9), 
                   model2 = c(0.3, 0.2, 0.4, 0.6, 0.5, 0.7))

# calculate performance measures for each set of predicted probabilities
ppm.all(x = prob, y = known)
#>              auc        ap   logloss     brier  ece
#> model1 0.7777778 0.8666667 0.5108256 0.1783333 0.35
#> model2 1.0000000 1.0000000 0.4418820 0.1316667 0.35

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

# fit Parafac model and use third mode weights to tune classification
# methods, to predict class labels, and to return classification
# performance measures pooled across multiple train-test splits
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

# calculate probability performance measures for the same train-test splits
probmeasure <- ppm.all(x = output)

# print average of each measure across train-test splits
probmeasure$mean
#>                auc        ap   logloss     brier       ece
#> fac.3plr 0.9048285 0.8733286 0.4199522 0.1323366 0.1843102
#> fac.3svm 0.9238983 0.9086783 0.4086664 0.1334328 0.1934654
```
