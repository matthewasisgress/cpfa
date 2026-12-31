\name{rpm.all}
\alias{rpm.all}
\title{
Wrapper for Calculating Regression Performance Measures
}
\description{
Applies function \code{rpm} to multiple sets of predicted values. Each set of 
predicted values is evaluated against the same set of known values. Works with 
output from function \code{predict.tunecpfa} when \code{family = "gaussian"}, 
and calculates regression performance measures for multiple methods or numbers 
of components.
}
\usage{
rpm.all(x, y)
}
\arguments{
\item{x}{
  A data frame where each column contains a set of predicted values of class 
  numeric or integer. Column names must be unique. Cannot contain missing or 
  infinite values.
}
\item{y}{
  Known values of the response of class numeric or integer. Must have length 
  equal to the number of rows of \code{x}. Cannot contain missing or infinite 
  values.
}
}
\details{
Wrapper function that applies function \code{rpm} to multiple sets of predicted 
values and one set of known values. Note that, as for function \code{cpm.all}, 
the known values are provided in argument \code{y}. See help file for function 
\code{rpm} for additional details.
}
\value{
Returns a data frame containing regression performance measures where each row 
contains measures for one column of input \code{x}. See help file for function 
\code{rpm} for a description of each measure.
}
\author{
Matthew A. Asisgress <mattgress@protonmail.ch>
}
\examples{
# define known values and two sets of predicted values of a numeric response
known <- c(3.1, 4.8, 2.2, 5.9, 4.0)
predicted <- data.frame(model1 = c(2.7, 5.1, 2.9, 5.2, 4.3), 
                        model2 = c(3.9, 4.1, 3.0, 4.6, 4.2))

# calculate performance measures for each set of predicted values
rpm.all(x = predicted, y = known)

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

# predict response
predict.values <- predict(object = tune.object, newdata = data$X[, , 81:100], 
                          type = "response")

# calculate performance measures for predicted values
rpm.all(x = predict.values, y = data$y[81:100])
}