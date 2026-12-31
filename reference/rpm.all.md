# Wrapper for Calculating Regression Performance Measures

Applies function `rpm` to multiple sets of predicted values. Each set of
predicted values is evaluated against the same set of known values.
Works with output from function `predict.tunecpfa` when
`family = "gaussian"`, and calculates regression performance measures
for multiple methods or numbers of components.

## Usage

``` r
rpm.all(x, y)
```

## Arguments

- x:

  A data frame where each column contains a set of predicted values of
  class numeric or integer. Column names must be unique. Cannot contain
  missing or infinite values.

- y:

  Known values of the response of class numeric or integer. Must have
  length equal to the number of rows of `x`. Cannot contain missing or
  infinite values.

## Details

Wrapper function that applies function `rpm` to multiple sets of
predicted values and one set of known values. Note that, as for function
`cpm.all`, the known values are provided in argument `y`. See help file
for function `rpm` for additional details.

## Value

Returns a data frame containing regression performance measures where
each row contains measures for one column of input `x`. See help file
for function `rpm` for a description of each measure.

## Author

Matthew A. Asisgress \<mattgress@protonmail.ch\>

## Examples

``` r
# define known values and two sets of predicted values of a numeric response
known <- c(3.1, 4.8, 2.2, 5.9, 4.0)
predicted <- data.frame(model1 = c(2.7, 5.1, 2.9, 5.2, 4.3), 
                        model2 = c(3.9, 4.1, 3.0, 4.6, 4.2))

# calculate performance measures for each set of predicted values
rpm.all(x = predicted, y = known)
#>          mse      rmse  mae mdae       rsq       cor
#> model1 0.264 0.5138093 0.48  0.4 0.8409639 0.9229092
#> model2 0.700 0.8366600 0.76  0.8 0.5783133 0.9084562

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
                        model = "parafac", nfac = 2, nfolds = 5, 
                        method = method, family = "gaussian", 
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

# predict response
predict.values <- predict(object = tune.object, newdata = data$X[, , 81:100], 
                          type = "response")

# calculate performance measures for predicted values
rpm.all(x = predict.values, y = data$y[81:100])
#>                mse      rmse       mae      mdae       rsq       cor
#> fac.2plr 0.2456747 0.4956558 0.4008282 0.3058838 0.6894240 0.8349715
#> fac.2svm 0.2812493 0.5303294 0.4107754 0.2852939 0.6444514 0.8372350
```
