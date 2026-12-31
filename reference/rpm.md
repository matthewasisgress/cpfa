# Regression Performance Measures

Calculates multiple performance measures for regression. Uses known
values of a numeric response and evaluates against predicted values.

## Usage

``` r
rpm(x, y)
```

## Arguments

- x:

  Known values of the response of class numeric or integer. Cannot
  contain missing or infinite values.

- y:

  Predicted values of the response of class numeric or integer. Must
  have the same length as input `x`. Cannot contain missing or infinite
  values.

## Details

Multiple evaluation measures are calculated. Measures include: mean
squared error (MSE); root mean squared error (RMSE); mean absolute error
(MAE); median absolute error (MDAE); R-squared (RSQ); and the
correlation between known and predicted values (COR).

Computational details:

MSE = mean((x - y)^2).

RMSE = sqrt(MSE).

MAE = mean(abs(x - y)).

MDAE = median(abs(x - y)).

RSQ = 1 - (sum((x - y)^2) / sum((x - mean(x))^2)).

COR = cor(x, y), the Pearson correlation.

For MSE, RMSE, MAE, and MDAE, lower values indicate better performance.
RMSE, MAE, and MDAE are in units of the response, while MSE is in
squared units of the response. For RSQ and COR, higher values indicate
better performance.

RSQ compares predictions to the mean of the known values in input `x`.
It is 1 when predictions are perfect, 0 when predictions perform as well
as the mean of `x`, and negative when predictions perform worse than the
mean of `x`. RSQ is not the square of COR, because COR ignores
differences in location and scale between known and predicted values.

RSQ is NA when `x` contains only a single unique value. COR is NA when
either `x` or `y` contains only a single unique value. For example, both
are NA when only one observation is provided.

## Value

Returns a data frame with one row and the following performance
measures:

- mse:

  Mean squared error (MSE).

- rmse:

  Root mean squared error (RMSE).

- mae:

  Mean absolute error (MAE).

- mdae:

  Median absolute error (MDAE).

- rsq:

  R-squared (RSQ).

- cor:

  Pearson correlation between known and predicted values (COR).

## Author

Matthew A. Asisgress \<mattgress@protonmail.ch\>

## See also

See help file for function `rpm.all` to evaluate multiple sets of
predicted values, and see help file for function `cpm` for
classification performance measures.

## Examples

``` r
# define known values and predicted values of a numeric response
known <- c(3.1, 4.8, 2.2, 5.9, 4.0)
predicted <- c(2.7, 5.1, 2.9, 5.2, 4.3)

# calculate performance measures
rpm(x = known, y = predicted)
#>     mse      rmse  mae mdae       rsq       cor
#> 1 0.264 0.5138093 0.48  0.4 0.8409639 0.9229092
```
