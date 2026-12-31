ppm <-
  function(x, y, level = NULL, prior = NULL, multi = c("ovr", "ovo"),
           nbins = 10)
{
    if (!(inherits(x, c("numeric", "factor", "integer")))) {
      stop("Input 'x' must be of class 'numeric', 'factor', or 'integer'.")
    }
    if (is.data.frame(y)) {y <- as.matrix(y)}
    if (!(is.numeric(y))) {
      stop("Input 'y' must be a numeric vector, a numeric matrix, or a data \n
           frame that only contains numeric columns.")
    }
    if (length(dim(y)) > 2L) {
      stop("Input 'y' cannot have more than two dimensions.")
    }
    if (length(x) == 0L) {stop("Input 'x' must contain at least one value.")}
    if (any(is.na(x))) {stop("Input 'x' cannot contain missing values.")}
    if (any(is.infinite(x))) {stop("Input 'x' cannot contain infinite values.")}
    if (any(is.na(y))) {stop("Input 'y' cannot contain missing values.")}
    if (!(is.matrix(y))) {y <- as.matrix(as.numeric(y))}
    if (nrow(y) != length(x)) {
      stop("Input 'x' must have length equal to the number of observations \n
           in input 'y'.")
    }
    if ((any(y < 0)) || (any(y > 1))) {
      stop("Input 'y' must contain class probabilities between 0 and 1, \n
           inclusive.")
    }
    if (ncol(y) == 1L) {y <- unname(cbind(1 - y, y))}
    llev <- ncol(y)
    if (is.null(level)) {
      if (is.factor(x)) {
        level <- levels(x)
      } else {
        level <- sort(unique(x))
        codes <- 1:llev - 1
        if ((0 %in% level) && (all(level %in% codes))) {level <- codes}
      }
      if (length(level) != llev) {
        stop("Input 'x' does not have the same number of classes as input \n
             'y'. If 'x' does not contain all classes, must input argument \n
             'level' to specify all classes.")
      }
    } else {
      if (!(inherits(level, c("numeric", "integer", "character")))) {
        stop("Input 'level' must be of class 'numeric', 'integer' \n
             or 'character'.")
      }
      if (length(level) != llev) {
        stop("Input 'level' must contain as many values as the number of \n
             classes in input 'y'.")
      }
    }
    level <- as.character(level)
    if (any(is.na(level))) {
      stop("Input 'level' cannot contain missing values.")
    }
    if (any(duplicated(level))) {
      stop("Input 'level' cannot contain duplicate values.")
    }
    x <- match(as.character(x), level)
    if (any(is.na(x))) {
      stop("Input 'x' cannot contain values that are missing from input \n
           'level'.")
    }
    if (all(level %in% colnames(y))) {y <- y[, level, drop = FALSE]}
    if (any(abs(rowSums(y) - 1) > 1e-5)) {
      stop("Input 'y' must contain rows that sum to 1 when a column is \n
           provided for each class.")
    }
    if (!(is.null(prior))) {
      if (!(is.numeric(prior))) {
        stop("Input 'prior' must be of class 'numeric' when provided.")
      }
      if (length(prior) != llev) {
        stop("When inputted, 'prior' must contain as many values as the \n
              number of classes.")
      }
      if (any(is.na(prior))) {
        stop("When inputted, 'prior' cannot contain missing values.")
      }
      if ((any(prior < 0)) || (any(prior > 1))) {
        stop("When inputted, 'prior' must only contain values between 0 \n
             and 1, inclusive.")
      }
      if (abs(sum(prior) - 1) > 1e-8) {
        stop("When inputted, 'prior' must contain values that sum to 1.")
      }
    }
    if (is.null(prior)) {prior <- rep((1 / llev), llev)}
    multi <- match.arg(multi)
    numcheck(nbins)
    if ((nbins < 1) || (nbins != floor(nbins))) {
      stop("Input 'nbins' must be an integer value of 1 or greater.")
    }
    rankauc <- function(score, pos) {
      npos <- as.numeric(sum(pos)); nneg <- length(pos) - npos
      if ((npos == 0) || (nneg == 0)) {return(NaN)}
      ranksum <- sum(rank(score)[pos])
      return((ranksum - npos * (npos + 1) / 2) / (npos * nneg))
    }
    avgprec <- function(score, pos) {
      if (sum(pos) == 0) {return(NaN)}
      ord <- order(score, decreasing = TRUE)
      last <- c(diff(score[ord]) != 0, TRUE)
      tp <- cumsum(pos[ord])[last]
      precision <- tp / which(last)
      return(sum(diff(c(0, tp / sum(pos))) * precision))
    }
    if (llev == 2) {
      pos <- (x == 2)
      auc <- rankauc(y[, 2], pos)
      ap <- avgprec(y[, 2], pos)
      brier <- mean((y[, 2] - pos)^2)
      conf <- y[, 2]; hit <- pos
    } else {
      ap.sum <- auc.sum <- rep(0, llev)
      for (h in which(prior > 0)) {
         ap.sum[h] <- avgprec(y[, h], (x == h))
         auc.sum[h] <- rankauc(y[, h], (x == h))
      }
      ap <- sum(prior * ap.sum)
      if (multi == "ovr") {
        auc <- sum(prior * auc.sum)
      } else {
        pairindex <- combn(llev, 2)
        auc.pair <- rep(0, ncol(pairindex))
        for (h in 1:ncol(pairindex)) {
           m1 <- pairindex[1, h]; m2 <- pairindex[2, h]
           inpair <- (x == m1) | (x == m2)
           auc.pair[h] <- (rankauc(y[inpair, m1], (x[inpair] == m1)) +
                             rankauc(y[inpair, m2], (x[inpair] == m2))) / 2
        }
        auc <- mean(auc.pair)
      }
      brier <- mean(rowSums((y - diag(llev)[x, , drop = FALSE])^2))
      conf <- apply(y, 1, max); hit <- (apply(y, 1, which.max) == x)
    }
    ptrue <- y[cbind(seq_along(x), x)]
    logloss <- mean(-log(pmax(ptrue, 1e-15)))
    bins <- findInterval(conf, seq(0, 1, length.out = nbins + 1),
                         left.open = TRUE, rightmost.closed = TRUE)
    ece <- sum(abs(tapply(hit - conf, bins, sum))) / length(x)
    prob.eval <- data.frame(auc = auc, ap = ap, logloss = logloss,
                            brier = brier, ece = ece)
    return(prob.eval)
}