famcheck <- 
  function(y, family) 
{
    families <- c("binomial", "multinomial", "gaussian")
    famid <- pmatch(tolower(family), families)
    lfam <- length(famid)
    if (any(is.na(famid))) {
      stop("Input 'family' must be a character value, either 'binomial', \n
           'multinomial', or 'gaussian'.", call. = FALSE)
    }
    if (lfam == 0L) {
      stop("Input 'family' must not be NULL.", call. = FALSE)
    } else if (lfam == 1L) {
      family <- families[famid]
    } else if (is.factor(y) && (length(levels(y)) <= 2L)) {
      family <- "binomial"
      warning("Input 'family' was not specified. Two classes detected: \n
              defaulting to family = 'binomial'.", call. = FALSE)
    } else if (is.factor(y)) {
      family <- "multinomial"
      warning("Input 'family' was not specified. Three or more classes \n 
              detected: defaulting to family = 'multinomial'.", call. = FALSE)
    } else if (is.numeric(y) && (3L %in% famid)) {
      family <- "gaussian"
      warning("Input 'family' was not specified. Input 'y' is numeric: \n
              defaulting to family = 'gaussian'. If 'y' contains class \n
              labels, 'y' must be of class 'factor'.", call. = FALSE)
    } else {
      stop("Input 'y' must be of class 'factor' for classification or of \n
           class 'numeric' for regression.", call. = FALSE)
    }
    if (family == "gaussian") {
      if (!(is.numeric(y))) {
        stop("Input 'y' must be of class 'numeric' when 'family' is \n
             'gaussian'.", call. = FALSE)
      }
      if (any(is.na(y))) {
        stop("Input 'y' cannot contain missing values.", call. = FALSE)
      }
      if (any(is.infinite(y))) {
        stop("Input 'y' cannot contain Inf values.", call. = FALSE)
      }
      if (length(unique(as.vector(y))) < 2L) {
        stop("Input 'y' must have non-zero variance when 'family' is \n
             'gaussian'.", call. = FALSE)
      }
    } else {
      if (!(is.factor(y))) {
        stop("Input 'y' must be of class 'factor' when 'family' is 'binomial' \n
             or 'multinomial'. For a numeric response, use 'gaussian' for \n
             input 'family'.", call. = FALSE)
      }
      if (any(is.na(y))) {
        stop("Input 'y' cannot contain missing values.", call. = FALSE)
      }
      if (length(unique(y)) < 2L) {
        stop("Input 'y' contains less than two unique labels. Need to provide \n
             at least two unique labels. If using function 'cpfa', a training \n
             split can lack a rare class. In that case, consider setting \n
             input 'stratify' to TRUE.", call. = FALSE)
      }
      ylev <- length(levels(y))
      ylabels <- as.character(0:(ylev - 1))
      if (!(all(levels(y) %in% ylabels))) {
        stop("Input 'y' must contain labels of 0 and 1 for binary problems, \n
             or 0, 1, 2, ..., for multiclass problems.", call. = FALSE)
      }
      if (!(identical(levels(y), ylabels))) {
        stop("Input 'y' must have factor levels in increasing order (i.e., 0, \n
             1, 2, ...). To reorder the levels without changing the labels, \n
             use factor(y, levels = 0:(K - 1)), where K is the number of \n
             classes.", call. = FALSE)
      }
      if ((family == "binomial") && (!(ylev == 2L))) {
        stop("Input 'family' was detected as 'binomial', but there are not \n
             exactly two classes. When 'family' is 'binomial', there must be \n
             exactly two classes.", call. = FALSE)
      }
      if ((family == "multinomial") && (!(ylev > 2L))) {
        stop("Input 'family' was detected as 'multinomial', but there are not \n
             more than two classes. When 'family' is 'multinomial', there \n 
             must be more than two classes.", call. = FALSE)
      }
    }
    return(family)
}