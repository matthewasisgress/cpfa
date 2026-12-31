kcv.plr <-
  function(x, y, foldid = NULL, alpha, nfolds = NULL, 
           family = c("binomial", "multinomial", "gaussian"), offset = NULL, 
           lambda = NULL, weights = NULL, standardize = FALSE, grouped = TRUE, 
           keep = FALSE, parallel = FALSE, maxit = 1e6) 
{
    folds <- kcvcheck(y = y, nfolds = nfolds, parallel = parallel, 
                      foldid = foldid)
    nfolds <- folds$nfolds; foldid <- folds$foldid; parallel <- folds$parallel
    family <- match.arg(family)
    if (family != "gaussian") {
      if (!(is.factor(y))) {y <- factor(y)}
      ycode <- as.numeric(y) - 1
    }
    lalpha <- length(alpha)
    cvlist <- vector("list", lalpha)
    if (ncol(x) == 1) {x <- cbind(x, 0)}
    if ((is.null(weights)) && (family == "gaussian")) {
      weights <- rep(1, length(y))
    }
    if (is.null(weights)) {
      frac <- table(y) / length(y)
      names(frac) <- seq_along(levels(y)) - 1
      wtemp <- as.numeric(frac[y])
      weights <- 1 / (wtemp * (length(y) / sum(wtemp)))
    }
    if (nfolds == 2) {
      if (family == "binomial") {threshold <- 0.5}
      stor.cvm <- stor.error <- rep(NA, lalpha)
      stor.minlam <- rep(NA, lalpha)
      offset1 <- offset2 <- NULL
      if (!(is.null(offset))) {
        offset <- as.matrix(offset)
        offset1 <- offset[foldid == 1, , drop = FALSE]
        offset2 <- offset[foldid == 2, , drop = FALSE]
      }
      for (h in 1:lalpha) {
         v.alpha <- alpha[h]
         x1 <- x[foldid == 1, , drop = FALSE]
         x2 <- x[foldid == 2, , drop = FALSE]
         y1 <- y[foldid == 1]
         y2 <- y[foldid == 2]
         if (family != "gaussian") {
           code1 <- ycode[foldid == 1]
           code2 <- ycode[foldid == 2]
         }
         fweight <- cbind(foldid, weights)
         weight1 <- fweight[which(fweight[, 1] == 1), 2]
         weight2 <- fweight[which(fweight[, 1] == 2), 2]
         cvlist[[h]] <- fit0 <- glmnet(x, y, family = family, weights = weights, 
                                       alpha = v.alpha, lambda = lambda, 
                                       offset = offset, 
                                       control = list(maxit = maxit),
                                       standardize = standardize)
         lam <- fit0$lambda
         nlam <- length(fit0$lambda)
         fit1 <- glmnet(x1, y1, family = family, lambda = lam, alpha = v.alpha, 
                        weights = weight1, standardize = standardize, 
                        offset = offset1, control = list(maxit = maxit))
         fit2 <- glmnet(x2, y2, family = family, lambda = lam, alpha = v.alpha, 
                        weights = weight2, standardize = standardize, 
                        offset = offset2, control = list(maxit = maxit))
         pred1 <- predict(fit2, newx = x1, type = "response", s = lam, 
                          newoffset = offset1)
         pred2 <- predict(fit1, newx = x2, type = "response", s = lam, 
                          newoffset = offset2)
         cvm <- error <- rep(NA, nlam)
         for (i in 1:nlam) {
            if (family == "binomial") {
              class1 <- as.numeric(pred1[, i] > threshold)
              class2 <- as.numeric(pred2[, i] > threshold)
              prob1 <- ifelse(code1 == 1, pred1[, i], 1 - pred1[, i])
              prob2 <- ifelse(code2 == 1, pred2[, i], 1 - pred2[, i])
            }
            if (family == "multinomial") {
              class1 <- as.numeric((apply(pred1[, , i, drop = FALSE], 1, 
                                          which.max))) - 1
              class2 <- as.numeric((apply(pred2[, , i, drop = FALSE], 1, 
                                          which.max))) - 1
              prob1 <- pred1[cbind(seq_along(code1), code1 + 1, i)]
              prob2 <- pred2[cbind(seq_along(code2), code2 + 1, i)]
            }
            if (family == "gaussian") {
              precvm <- mean((pred1[, i] - y1)^2) + mean((pred2[, i] - y2)^2)
              cvm[i] <- error[i] <- precvm / 2
            } else {
              prob <- pmin(pmax(c(prob1, prob2), 1e-5), 1 - 1e-5)
              cvm[i] <- -2 * sum(c(weight1, weight2) * log(prob)) / sum(weights)
              prerror <- ((1 - mean(class1 == code1)) + 
                            (1 - mean(class2 == code2)))
              error[i] <- prerror / 2
            }
         }
         minid <- which.min(cvm)
         stor.cvm[h] <- cvm[minid]
         stor.error[h] <- error[minid]
         stor.minlam[h] <- lam[minid]
      }
      minid <- which.min(stor.cvm)
      return(list(alpha.id = minid, plr.fit = cvlist[[minid]], 
                  error = stor.error[minid], lambda.min = stor.minlam[minid]))
    } else {
      if (family == "gaussian") {
        type.measure <- "mse"
      } else {
        type.measure <- "deviance"
      }
      for (h in 1:lalpha) {
         cvlist[[h]] <- cv.glmnet(x, y, family = family, offset = offset,
                                  weights = weights, 
                                  type.measure = type.measure, 
                                  nfolds = nfolds, foldid = foldid, 
                                  alpha = alpha[h], lambda = lambda, 
                                  grouped = grouped, keep = TRUE, 
                                  parallel = parallel, 
                                  control = list(maxit = maxit), 
                                  standardize = standardize)
      }
      mincv <- sapply(cvlist, function(x) min(x$cvm))
      minid <- which.min(mincv)
      plr.fit <- cvlist[[minid]]
      lamid <- match(plr.fit$lambda.min, plr.fit$glmnet.fit$lambda)
      if (family == "gaussian") {
        sqerror <- (plr.fit$fit.preval[, lamid] - y)^2
        error <- mean(tapply(sqerror, foldid, mean))
      } else {
        if (family == "binomial") {
          plr.prob <- 1 / (1 + exp(-plr.fit$fit.preval[, lamid]))
          plr.pred <- as.numeric(plr.prob > 0.5)
        } else {
          plr.prob <- plr.fit$fit.preval[, , lamid]
          plr.pred <- as.numeric((apply(plr.prob, 1, which.max))) - 1
        }
        error <- mean(tapply(plr.pred != ycode, foldid, mean))
      }
      if (keep == FALSE) {plr.fit$fit.preval <- plr.fit$foldid <- NULL}
      return(list(alpha.id = minid, plr.fit = plr.fit, error = error))
    } 
}