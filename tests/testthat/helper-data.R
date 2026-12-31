if (Sys.getenv("NOT_CRAN") != "true") {
  try(xgboost::xgb.set.config(nthread = 2), silent = TRUE)
}

allmethods <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM")
regmethods <- allmethods[-5]
ensmethods <- allmethods[-c(3, 5)]

params <- list(alpha = c(0, 1), gamma = c(0.01, 0.1), cost = c(1, 4), 
               ntree = 50, nodesize = 5, size = 2, decay = c(0.1, 1), 
               rda.alpha = c(0.1, 0.5), delta = c(0, 0.5), eta = 0.3, 
               max.depth = 2, subsample = 0.8, nrounds = 20)

tuning <- list(PLR = "alpha", SVM = c("gamma", "cost"), 
               RF = c("ntree", "nodesize"), NN = c("size", "decay"), 
               RDA = c("rda.alpha", "delta"), 
               GBM = c("eta", "max.depth", "subsample", "nrounds"))

outersum <- 
  function(weights) 
{
    total <- 0
    for (r in 1:ncol(weights[[1]])) {
       total <- total + Reduce(outer, lapply(weights, function(m) m[, r]))
    }
    return(total)
}

makedata <- 
  function(model = "parafac", modes = 3, nclass = 2, nobs = 60, seed = 1) 
{
    set.seed(seed)
    y <- factor(rep(1:nclass - 1, length.out = nobs))
    scores <- cbind(rnorm(nobs) + 2 * (as.numeric(y) - 1), rnorm(nobs))
    if (model == "parafac2") {scores <- abs(scores) + 0.5}
    ynum <- 50 + 10 * scores[, 1] + rnorm(nobs, sd = 3)
    Amat <- cbind(seq(-1, 1, length.out = 6), c(1, -1, 1, 1, -1, 1))
    Bmat <- cbind(c(1, 0.5, 0, -0.5, 1), c(0.2, 1, -1, 0.6, 0.4))
    Cmat <- cbind(c(1, 0.3, 0.8), c(-0.5, 1, 0.5))
    if (model == "pca") {
      x <- scores %*% t(rbind(Amat, Bmat))
      x <- x + rnorm(length(x), sd = 0.2)
    } else if (model == "parafac") {
      weights <- list(Amat, Bmat, scores)
      if (modes == 4) {weights <- list(Amat, Bmat, Cmat, scores)}
      x <- outersum(weights)
      x <- x + rnorm(length(x), sd = 0.2)
    } else {
      x <- lapply(1:nobs, function(k) {
             nrows <- 6 + k %% 3
             ortho <- qr.Q(qr(matrix(rnorm(nrows * 2), nrows, 2)))
             Ak <- ortho %*% matrix(c(1, 0.3, 0.3, 1), 2) %*% diag(scores[k, ])
             weights <- list(Ak, Bmat)
             if (modes == 4) {weights <- list(Ak, Bmat, Cmat)}
             xk <- outersum(weights)
             return(xk + rnorm(length(xk), sd = 0.05))})
    }
    return(list(x = x, y = y, ynum = ynum, scores = scores))
}

makeequal <- 
  function(model = "parafac", nobs = 60) 
{
    set.seed(2)
    scores <- matrix(rnorm(3 * nobs), nobs)
    if (model == "parafac2") {scores <- abs(scores) + 0.5}
    Amat <- 3 * qr.Q(qr(matrix(rnorm(18), 6)))
    Bmat <- 2 * qr.Q(qr(matrix(rnorm(15), 5)))
    if (model == "parafac") {
      x <- outersum(list(Amat, Bmat, scores))
      x <- x + rnorm(length(x), sd = 0.2)
    } else {
      x <- lapply(1:nobs, function(k) {
             nrows <- 6 + k %% 3
             Ak <- qr.Q(qr(matrix(rnorm(nrows * 3), nrows))) %*% 
                     diag(scores[k, ])
             return(Ak %*% t(Bmat) + rnorm(nrows * 5, sd = 0.05))})
    }
    ynum <- as.numeric(scores %*% c(2, -1, 0))
    three <- cut(ynum, quantile(ynum, 0:3 / 3), 0:2, include.lowest = TRUE)
    return(list(x = x, ynum = ynum, three = three, 
                y = factor((ynum > median(ynum)) + 0)))
}

makepositive <- 
  function(nobs = 60) 
{
    dat <- makedata(nobs = nobs)
    set.seed(1)
    weights <- list(matrix(abs(rnorm(12)), 6), matrix(abs(rnorm(10)), 5), 
                    abs(dat$scores))
    dat$x <- outersum(weights) + rnorm(length(dat$x), sd = 0.2)
    return(dat)
}

multiwayfit <- list(parafac = multiway::parafac, parafac2 = multiway::parafac2)

abnormal <- 
  function(name) 
{
    return(function(...) {
      fit <- multiwayfit[[name]](...)
      if (is.null(fit$D)) {last <- "C"} else {last <- "D"}
      if (ncol(fit[[last]]) > 1) {
        fit[[last]][, 2] <- 0
        fit$cflag <- 2
      }
      return(fit)
    })
}

subobs <- 
  function(x, ids) 
{
    if (is.list(x)) {return(x[ids])}
    if (is.matrix(x)) {return(x[ids, , drop = FALSE])}
    if (length(dim(x)) == 3) {return(x[, , ids, drop = FALSE])}
    return(x[, , , ids, drop = FALSE])
}

constraint <- 
  function(model, modes = 3) 
{
    if (model == "parafac2") {last <- "nonneg"} else {last <- "uncons"}
    return(c(rep("uncons", modes - 1), last))
}

quiet <- 
  function(code) 
{
    withCallingHandlers(code, warning = function(w) {
      known <- "fewer than 8|Convergence for|did not converge|mismatched"
      if (grepl(known, conditionMessage(w))) {invokeRestart("muffleWarning")}
    })
}

tfit <- 
  function(x, y, model = "parafac", nfac = 2, method = "PLR", 
           family = "binomial", nfolds = 3, modes = 3, ...) 
{
    arg <- list(x = x, y = y, model = model, nfac = nfac, method = method, 
                family = family, nfolds = nfolds, parameters = params, 
                verbose = FALSE)
    if (!("pca" %in% model)) {
      arg <- c(arg, list(nstart = 2, const = constraint(model[1], modes)))
    }
    arg[names(list(...))] <- list(...)
    set.seed(10)
    return(quiet(do.call(tunecpfa, arg)))
}

splits <- 
  function(x, y, model = "parafac", nfac = 1:2, method = "PLR",
           family = "binomial", nrep = 3, modes = 3, ...) 
{
    arg <- list(x = x, y = y, model = model, nfac = nfac, nrep = nrep, 
                ratio = 0.7, nfolds = 3, method = method, family = family, 
                parameters = params, type.out = "measures", verbose = FALSE)
    if (!("pca" %in% model)) {
      arg <- c(arg, list(nstart = 2, const = constraint(model[1], modes)))
    }
    arg[names(list(...))] <- list(...)
    return(quiet(do.call(cpfa, arg)))
}

stored <- new.env()
once <- 
  function(name, object) 
{
    if (is.null(stored[[name]])) {stored[[name]] <- object}
    return(stored[[name]])
}

tuned <- 
  function(family = "binomial", model = "parafac", modes = 3) 
{
    once(paste("tuned", family, model, modes), {
      dat <- makedata(model, modes, nclass = 2 + (family == "multinomial"))
      y <- dat$y
      if (family == "gaussian") {y <- dat$ynum}
      methods <- allmethods
      if (family == "gaussian") {methods <- regmethods}
      object <- tfit(subobs(dat$x, 1:45), y[1:45], model, nfac = 1:2, 
                     method = methods, family = family, modes = modes)
      list(object = object, newx = subobs(dat$x, 46:60), newy = y[46:60], 
           x = subobs(dat$x, 1:45), y = y[1:45])
    })
}

replicated <- 
  function(family = "binomial", model = "parafac", modes = 3) 
{
    once(paste("replicated", family, model, modes), {
      dat <- makedata(model, modes, nclass = 2 + (family == "multinomial"))
      y <- dat$y
      if (family == "gaussian") {y <- dat$ynum}
      methods <- allmethods
      if (family == "gaussian") {methods <- regmethods}
      splits(dat$x, y, model, method = methods, family = family, modes = modes, 
             align = (model != "pca"))
    })
}

aligned <- 
  function(family = "binomial", z = FALSE) 
{
    once(paste("aligned", family, z), {
      dat <- makedata(nclass = 2 + (family == "multinomial"))
      y <- dat$y
      if (family == "gaussian") {y <- dat$ynum}
      ages <- NULL
      if (z == TRUE) {
        ages <- matrix(rnorm(60), dimnames = list(NULL, "age"))
      }
      splits(dat$x, y, method = c("PLR", "SVM"), family = family, z = ages, 
             align = TRUE)
    })
}

reordered <- 
  function(family = "binomial", model = "parafac", align = TRUE) 
{
    once(paste("reordered", family, model, align), {
      dat <- makeequal(model)
      y <- switch(family, binomial = dat$y, multinomial = dat$three, 
                  gaussian = dat$ynum)
      splits(dat$x, y, model, nfac = 3, method = c("PLR", "SVM"), seeds = 1:3, 
             family = family, align = align)
    })
}

refit <- 
  function(object, i) 
{
    set.seed(i)
    train <- sample.int(length(object$y), size = length(object$trainIDs[[i]]))
    fit <- quiet(
             tunecpfa(subobs(object$X, train), object$y[train], 
                      model = object$model, nfac = object$nfac, nfolds = 3, 
                      method = object$method, family = object$family, 
                      parameters = params, verbose = FALSE, nstart = 2, 
                      const = constraint(object$model, object$lxdim)))
    return(fit)
}

direct <- 
  function(model, param, x, train = NULL, known = NULL) 
{
    if (inherits(model, c("cv.glmnet", "glmnet"))) {
      if (param$nfac == 1) {x <- cbind(x, 0)}
      out <- predict(model, x, s = param$lambda, type = "response")
    } else if ((inherits(model, "svm")) && (model$type == 3)) {
      out <- predict(model, x)
    } else if (inherits(model, "svm")) {
      out <- attr(predict(model, x, probability = TRUE), "probabilities")
      out <- out[, order(colnames(out)), drop = FALSE]
      out <- prop.table(out %*% diag(1 / as.numeric(table(known))), 1)
    } else if (inherits(model, "randomForest")) {
      if (model$type == "regression") {type <- "response"} else {type <- "prob"}
      out <- predict(model, unname(x), type = type)
    } else if (inherits(model, "rda")) {
      out <- predict(model, t(train), as.numeric(known) - 1, t(x), 
                     type = "posterior")
    } else if (inherits(model, "xgb.Booster")) {
      out <- predict(model, xgboost::xgb.DMatrix(x))
      if (!(is.matrix(out))) {out <- matrix(out, nrow(x), byrow = TRUE)}
    } else {
      out <- predict(model, x)
    }
    return(matrix(as.numeric(out), nrow(x)))
}

directone <- 
  function(object, i, w, name, x, ord = 1:ncol(x)) 
{
    ytrain <- object$y[object$trainIDs[[i]]]
    train <- as.matrix(object$train.weights$Classtrain.weights[[i]][[w]])
    model <- object$opt.model[[i]][[w]][[match(name, allmethods)]]
    out <- direct(model, object$opt.tune[[i]][w, ], x[, ord, drop = FALSE], 
                  train[, ord, drop = FALSE], ytrain)
    if (nlevels(ytrain) == 0) {out <- out * sd(ytrain) + mean(ytrain)}
    if (nlevels(ytrain) == 2) {out <- out[, ncol(out), drop = FALSE]}
    return(out)
}

directall <- 
  function(object, i) 
{
    out <- list()
    for (w in seq_along(object$nfac)) {
       x <- as.matrix(object$predweights[[i]][[w]])
       for (name in object$method) {
          label <- paste0("fac.", object$nfac[w], tolower(name))
          out[[label]] <- directone(object, i, w, name, x)
       }
    }
    return(out)
}

aslabel <- 
  function(prob) 
{
    if (ncol(prob) == 1) {return((prob[, 1] > 0.5) + 0)}
    return(max.col(prob, ties.method = "first") - 1)
}

features <- 
  function(nclass = 2, nobs = 60, nfolds = 4) 
{
    set.seed(3)
    y <- factor(rep(c(0, 1:nclass - 1), length.out = nobs))
    x <- cbind(rnorm(nobs) + 1.2 * as.numeric(y), rnorm(nobs))
    share <- as.numeric(table(y)[y]) / nobs
    return(list(x = x, y = y, ynum = x[, 1] + rnorm(nobs, sd = 0.5), 
                weights = mean(share) / share, 
                foldid = sample(rep(1:nfolds, length.out = nobs))))
}

classwt <- 
  function(y, w) 
{
    if (!(is.factor(y))) {return(NULL)}
    return(sapply(split(w, y), mean))
}

indicators <- 
  function(y) 
{
    return(outer(as.character(y), levels(y), "==") + 0)
}

bypackage <- list()

bypackage$plr <- list(
  fit = function(x, y, p, w) {
    if (ncol(x) == 1) {x <- cbind(x, 0)}
    family <- "gaussian"
    if (is.factor(y)) {family <- c("binomial", "multinomial")[nlevels(y) - 1]}
    glmnet::glmnet(x, y, family = family, weights = w, alpha = p[[1]], 
                   lambda = p[[2]], standardize = FALSE)
  })

bypackage$svm <- list(
  grid = expand.grid(c(0.05, 0.5), c(0.5, 2), c(0.4, 0.8)),
  fit = function(x, y, p, w, ...) {
    e1071::svm(x, y, gamma = p[[1]], cost = p[[2]], epsilon = p[[3]], 
               scale = FALSE, class.weights = classwt(y, w), ...)
  },
  pred = function(fit, xnew, x, y) predict(fit, xnew))

bypackage$rf <- list(
  grid = expand.grid(c(15, 30), c(2, 10)),
  fit = function(x, y, p, w) {
    randomForest::randomForest(x, y, ntree = p[[1]], nodesize = p[[2]], 
                               classwt = classwt(y, w))
  },
  pred = function(fit, xnew, x, y) predict(fit, xnew))

bypackage$nn <- list(
  grid = expand.grid(c(1, 2), c(0.1, 1)),
  fit = function(x, y, p, w) {
    if (is.factor(y)) {
      nnet::nnet(x, indicators(y), weights = w, size = p[[1]], 
                 decay = p[[2]], rang = 0.5, trace = FALSE, entropy = TRUE, 
                 softmax = (nlevels(y) > 2))
    } else {
      nnet::nnet(x, y, size = p[[1]], decay = p[[2]], rang = 0.5, 
                 trace = FALSE, linout = TRUE)
    }
  },
  pred = function(fit, xnew, x, y) {
    out <- predict(fit, xnew)
    if (!(is.factor(y))) {return(out[, 1])}
    return(max.col(out, ties.method = "first") - 1)
  })

bypackage$rda <- list(
  grid = expand.grid(c(0.1, 0.8), c(0, 0.5)),
  fit = function(x, y, p, w) {
    rda::rda(t(x), as.numeric(y) - 1, alpha = p[[1]], delta = p[[2]],
             prior = rep(1 / nlevels(y), nlevels(y)), regularization = "S", 
             trace = FALSE)
  },
  pred = function(fit, xnew, x, y) {
    predict(fit, t(x), as.numeric(y) - 1, t(xnew), type = "class") - 1
  })

bypackage$gbm <- list(
  grid = expand.grid(c(0.1, 0.5), c(1, 2), 1, c(5, 10)),
  fit = function(x, y, p, w) {
    param <- list(eta = p[[1]], max_depth = p[[2]], subsample = p[[3]], 
                  objective = "reg:squarederror")
    label <- y
    if (is.factor(y)) {
      label <- as.numeric(y) - 1
      param$objective <- "binary:logistic"
      if (nlevels(y) > 2) {
        param$objective <- "multi:softprob"
        param$num_class <- nlevels(y)
      }
    } else {
      w <- rep(1, length(y))
    }
    data <- xgboost::xgb.DMatrix(x, label = label, weight = w)
    xgboost::xgb.train(param, data, nrounds = p[[4]])
  },
  pred = function(fit, xnew, x, y) {
    out <- predict(fit, xgboost::xgb.DMatrix(xnew))
    if (!(is.factor(y))) {return(out)}
    if (nlevels(y) == 2) {return(as.numeric(out > 0.5))}
    if (!(is.matrix(out))) {out <- matrix(out, nrow(xnew), byrow = TRUE)}
    return(max.col(out, ties.method = "first") - 1)
  })

withoutclass <- 
  function(object, reps = 1) 
{
    for (i in reps) {
       ids <- object$testIDs[[i]]
       weights <- object$predweights[[i]]
       keep <- object$y[ids] != "2"
       for (w in 1:2) {
          for (model in object$opt.model[[i]][[w]][1:2]) {
             x <- as.matrix(weights[[w]])
             if (inherits(model, "svm")) {
               pred <- predict(model, x)
             } else {
               if (w == 1) {x <- cbind(x, 0)}
               pred <- predict(model, x, s = "lambda.min", type = "class")
             }
             keep <- keep & (as.character(pred) != "2")
          }
       }
       rows <- rep(which(keep), length.out = length(ids))
       object$testIDs[[i]] <- ids[rows]
       object$predweights[[i]] <- lapply(weights, function(m) {
                                    return(m[rows, , drop = FALSE])})
    }
    return(object)
}

vectorform <- 
  function(object, ...) 
{
    out <- stats::predict(object, ...)
    if ((inherits(object, "xgb.Booster")) && (is.matrix(out))) {
      out <- as.numeric(t(out))
    }
    return(out)
}

countwarnings <- 
  function(code, pattern) 
{
    count <- 0
    withCallingHandlers(code, warning = function(w) {
      if ((inherits(w, pattern)) || (grepl(pattern, conditionMessage(w)))) {
        count <<- count + 1
        invokeRestart("muffleWarning")
      }
    })
    return(count)
}

noplot <- 
  function(code) 
{
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    quiet(code)
}