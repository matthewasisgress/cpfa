plotcpfa <- 
  function(object, cmeasure = NULL, meanvalue = TRUE, supNum = FALSE, 
           cmode = NULL, parallel = FALSE, cl = NULL, scale.remode = NULL, 
           newscales = 1, scale.abmode = NULL, sign.remode = NULL, newsigns = 1, 
           sign.abmode = NULL, ...) 
{
    if (!(inherits(object, "wrapcpfa"))) {
      stop("Input 'object' must be of class 'wrapcpfa'.")
    }
    if (identical(object$family, "gaussian")) {
      cmeasures <- c("mse", "rmse", "mae", "mdae", "rsq", "cor")
      if (is.null(cmeasure)) {cmeasure <- "rmse"}
    } else {
      cmeasures <- c("err", "acc", "tpr", "fpr", "tnr", "fnr", "ppv", "npv", 
                     "fdr", "fom", "fs")
      if (is.null(cmeasure)) {cmeasure <- "acc"}
    }
    cmeasure <- tolower(cmeasure)
    if ((length(cmeasure) != 1L) || (!(cmeasure %in% cmeasures))) {
      stop("Input 'cmeasure' must contain a single acceptable value. See help \n
           file for acceptable values.")
    }
    logicheck(meanvalue); logicheck(supNum); logicheck(parallel)
    model <- object$model; const <- object$const
    X <- object$X
    if (is.null(X)) {
      stop("Input 'object' does not contain input data 'x' because argument \n
           'light' was TRUE in function 'cpfa'. Plots cannot be created.")
    }
    if (model != "pca") {
      if (is.null(scale.remode) != is.null(scale.abmode)) {
        stop("Inputs 'scale.remode' and 'scale.abmode' must be supplied \n
             together.")
      }
      if (is.null(sign.remode) != is.null(sign.abmode)) {
        stop("Inputs 'sign.remode' and 'sign.abmode' must be supplied \n
             together.")
      }
    }
    lxdim <- object$lxdim
    flattened <- object$flattened
    if (!(is.null(cmode))) {
      numcheck(cmode)
      if (model == "parafac") {
        if (!(cmode %in% (1:lxdim))) {
          stop("Input 'cmode' must be 1, 2, or 3 (or 4 if 'x' is four-way).")
        }
        modeval <- 1:lxdim
        mode.re <- c(modeval[-cmode], cmode)
        X <- aperm(X, mode.re)
      } 
      if (model == "pca") {
        if (flattened == TRUE) {
          warning("Input 'cmode' is ignored when 'model = pca' and when \n
                  original input 'x' in function 'cpfa' was a 3-way or 4-way \n
                  array, because 'x' was flattened to a 2-way matrix.")
        } else {
          if (!(cmode %in% (1:lxdim))) {
            stop("Input 'cmode' must be 1 or 2 when model was 'pca'.")
          } else if (cmode == 1L) {
            X <- X
          } else {
            X <- t(X)
          }
        }
      }
      if (model == "parafac2") {
        warning("Input 'cmode' is ignored when 'model = parafac2'. Last mode \n
                is classification mode by default.")
      }
    } else {
      if (model == "parafac") {
        cmode <- object$cmode
        modeval <- 1:lxdim
        mode.re <- c(modeval[-cmode], cmode)
        X <- aperm(X, mode.re)
      }
      if ((model == "pca") && (flattened == FALSE)) {
        cmode <- object$cmode
        if (cmode == 2L) {X <- t(X)}
      }
    }
    values <- object$descriptive
    if (is.null(values)) {
      values <- list(mean = apply(object$measure, 1:2, mean, na.rm = TRUE),
                     median = apply(object$measure, 1:2, median, na.rm = TRUE))
    }
    if (meanvalue == TRUE) {
      finalvalues <- values$mean
    } else {
      finalvalues <- values$median
    }
    vals <- finalvalues[, which(colnames(finalvalues) == cmeasure)]
    if (length(vals[!is.na(vals)]) == 0) {
      stop("For selected 'cmeasure', all values are 'NA'. Plots cannot be \n
           created. Consider checking output from function 'cpfa'.")
    }
    if (length(unique(object$nfac)) > 1L) {
      costcheck(method = toupper(object$method), family = object$family, 
                input = "object")
    }
    lowisbest <- c("err", "fpr", "fnr", "fdr", "fom", "mse", "rmse", "mae",
                   "mdae")
    if (cmeasure %in% lowisbest) {
      if (nrow(finalvalues) == 1L) {
        methodnfac <- rownames(finalvalues)
      } else {
        methodnfac <- names(which(vals == min(vals, na.rm = TRUE)))
      }
    } else {
      if (nrow(finalvalues) == 1L) {
        methodnfac <- rownames(finalvalues)
      } else {
        methodnfac <- names(which(vals == max(vals, na.rm = TRUE)))
      }
    }
    nfac.opt0 <- as.numeric(gsub("[^0-9]", "", methodnfac))
    nfac.opt <- min(nfac.opt0)
    outstor <- vector("list", 4)
    mapstor <- vector("list", 3)
    if (parallel == TRUE) {
      if (is.null(cl)) {
        cl <- makeCluster(max(1L, detectCores() - 1L, na.rm = TRUE))
        on.exit({stopCluster(cl); registerDoSEQ()}, add = TRUE)
      }
      ce <- clusterEvalQ(cl, library(multiway))
      clusterSetRNGStream(cl, iseed = sample.int(.Machine$integer.max, 1)) 
      registerDoParallel(cl)
    }
    if (model == "parafac") {
      pfac <- parafac(X = X, nfac = nfac.opt, const = const, cl = cl, 
                      parallel = parallel, ...)
      flagcheck(pfac$cflag, model, nfac.opt)
      if ((!(is.null(scale.remode))) && (!(is.null(scale.abmode)))) {
        pfac <- rescale(pfac, mode = scale.remode, newscale = newscales, 
                        absorb = scale.abmode)
      }
      if ((!(is.null(sign.remode))) && (!(is.null(sign.abmode)))) {
        pfac <- resign(pfac, mode = sign.remode, newsign = newsigns, 
                       absorb = sign.abmode)
      }
      mapstor[[1]] <- outstor[[1]] <- pfac$A
      mapstor[[2]] <- outstor[[2]] <- pfac$B   
      outstor[[3]] <- pfac$C
      if (lxdim == 4L) {
        mapstor[[3]] <- pfac$C
        outstor[[4]] <- pfac$D
      }
    } else if (model == "parafac2") {
      pfac <- parafac2(X = X, nfac = nfac.opt, const = const, cl = cl, 
                       parallel = parallel, ...)
      flagcheck(pfac$cflag, model, nfac.opt)
      if ((!(is.null(scale.remode))) && (!(is.null(scale.abmode)))) {
        pfac <- rescale(pfac, mode = scale.remode, newscale = newscales, 
                        absorb = scale.abmode)
      }
      if ((!(is.null(sign.remode))) && (!(is.null(sign.abmode)))) {
        pfac <- resign(pfac, mode = sign.remode, newsign = newsigns, 
                       absorb = sign.abmode)
      }
      outstor[[1]] <- pfac$A
      mapstor[[2]] <- outstor[[2]] <- pfac$B   
      outstor[[3]] <- pfac$C
      if (lxdim == 4L) {
        mapstor[[3]] <- pfac$C
        outstor[[4]] <- pfac$D
      }
    } else {
      xcent <- scale(X, center = TRUE, scale = FALSE)
      pcacenter <- attr(xcent, "scaled:center")
      USV <- svd(xcent)
      weights <- USV$v[, 1:nfac.opt, drop = FALSE]
      leftsing <- USV$u[, 1:nfac.opt, drop = FALSE]
      scores <- sweep(leftsing, 2, USV$d[1:nfac.opt], "*")
      if (const == "varimax") {
        if (nfac.opt != 1L) {
          varires <- varimax(weights)
          rotmat <- varires$rotmat
          weights <- unclass(as.matrix(varires$loadings))
          scores <- scores %*% rotmat
        }
      }
      mapstor[[1]] <- outstor[[1]] <- weights
      outstor[[2]] <- scores
    }
    plotlabels <- c("A Weights", "B Weights", "C Weights")
    plotlabels2 <- c(plotlabels, "D Weights")
    palette_colors <- colorRampPalette(c("red", "white", "green"))(50)
    op <- par(mfrow = c(1, 1))
    on.exit(par(op), add = TRUE)
    for (i in 1:3) {
       if (!(is.null(mapstor[[i]]))) {
         mat <- as.matrix(mapstor[[i]])
         mainlab <- plotlabels[i]
         rownames(mat) <- paste0("L", 1:nrow(mat))
         colnames(mat) <- paste0("C", 1:ncol(mat))
         maxabs <- max(abs(mat))
         if (ncol(mat) == 1) {
           zarg <- t(as.matrix(t(mat)[, nrow(mat):1]))
         } else {
           zarg <- as.matrix(t(mat)[, nrow(mat):1])
         }
         image(x = 1:ncol(mat), y = 1:nrow(mat), z = zarg, col = palette_colors, 
               xlab = "Components", ylab = "Levels", axes = FALSE, 
               zlim = c(-maxabs, maxabs), main = mainlab)
         axis(1, at = 1:ncol(mat), labels = colnames(mat))
         axis(2, at = 1:nrow(mat), labels = rev(rownames(mat)))
         box()
         if (!(supNum == TRUE)) {
           for (j in 1:nrow(mat)) {
              for (k in 1:ncol(mat)) {
                 text(x = k, y = (nrow(mat) - j + 1), cex = 0.8,
                      labels = round(mat[j, k], 2))
              }
           }
         }
       }
    }
    names(outstor) <- c("Aweights", "Bweights", "Cweights", "Dweights")
    return(outstor)
}