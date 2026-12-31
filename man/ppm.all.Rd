\name{ppm.all}
\alias{ppm.all}
\title{
Wrapper for Calculating Probability Performance Measures
}
\description{
Applies function \code{ppm} to multiple sets of predicted class probabilities. 
Each set of predicted probabilities is evaluated against the same set of known 
labels. Works with output from function \code{predict.tunecpfa} when 
\code{type = "prob"}, or with output from function \code{cpfa}, and calculates 
probability performance measures for multiple classifiers or numbers of 
components.
}
\usage{
ppm.all(x, y = NULL, ...)
}
\arguments{
\item{x}{
  A list where each element contains a set of predicted class probabilities, 
  such as output from function \code{predict.tunecpfa} when 
  \code{type = "prob"}. See argument \code{y} in the help file for function 
  \code{ppm} for allowed elements. Names, if provided, must be unique. For 
  binary classification, can also be a data frame where each column contains 
  predicted probabilities of the positive class. Alternatively, an object of 
  class 'wrapcpfa' from function \code{cpfa}.
}
\item{y}{
  Known class labels of class numeric, factor, or integer. Ignored when 
  \code{x} is of class 'wrapcpfa', because known class labels in \code{x} are 
  used.
}
\item{...}{
  Additional arguments passed to function \code{ppm} for calculating 
  probability performance measures. Argument \code{level} is ignored with a 
  warning when \code{x} is of class 'wrapcpfa', because class labels in 
  \code{x} are used.
}
}
\details{
Wrapper function that applies function \code{ppm} to multiple sets of predicted 
class probabilities and one set of known class labels. Note that, as for 
function \code{cpm.all}, known class labels are provided in argument \code{y}. 
See help file for function \code{ppm} for additional details.

When \code{x} is of class 'wrapcpfa', the classification models stored in 
\code{x} are used to predict class probabilities for the test set of each 
replication. Models are not fit again. As such, probability performance 
measures are calculated for the same train-test splits as the classification 
performance measures in \code{x}. Note that methods can differ in how they 
account for class imbalance (see argument \code{prior} in the help file for 
function \code{cpfa}). A warning is given when \code{x} contains SVM and was 
created with a version of this package before version 1.4.0, because class 
probabilities for SVM did not follow \code{prior} in these versions. An error 
is given when \code{family = "gaussian"} was used in function \code{cpfa}, 
because class probabilities are not available for a numeric response.
}
\value{
Returns a data frame containing probability performance measures where each row 
contains measures for one element of input \code{x}. See help file for function 
\code{ppm} for a description of each measure.

If \code{x} is of class 'wrapcpfa', returns a list with the following elements 
instead:

\item{mean}{
  Mean of each measure across replications. A matrix where rows contain 
  combinations of number of components and classification method, and where 
  columns contain measures.
}
\item{median}{
  Median of each measure across replications.
}
\item{sd}{
  Standard deviation of each measure across replications.
}
\item{measure}{
  Three-way array containing all measures, where the third mode contains 
  replications. Measures that are NaN in a replication are left out of 
  \code{mean}, \code{median}, and \code{sd}.
}
}
\references{
See help file for function \code{ppm} for a list of references.
}
\author{
Matthew A. Asisgress <mattgress@protonmail.ch>
}
\examples{
# define known class labels and two sets of predicted probabilities
known <- c(0, 0, 0, 1, 1, 1)
prob <- data.frame(model1 = c(0.1, 0.4, 0.6, 0.3, 0.8, 0.9), 
                   model2 = c(0.3, 0.2, 0.4, 0.6, 0.5, 0.7))

# calculate performance measures for each set of predicted probabilities
ppm.all(x = prob, y = known)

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

# calculate probability performance measures for the same train-test splits
probmeasure <- ppm.all(x = output)

# print average of each measure across train-test splits
probmeasure$mean
}