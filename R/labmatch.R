labmatch <- 
  function(fac, ref) 
{
    labels <- levels(fac)
    codes <- seq_along(labels) - 1
    numlabels <- suppressWarnings(as.numeric(labels))
    matched <- all(ref %in% labels)
    if (any(is.na(numlabels))) {
      if (matched == TRUE) {newlabels <- labels} else {newlabels <- codes}
    } else if ((matched == FALSE) && (all(ref %in% codes))) {
      newlabels <- codes
    } else {
      newlabels <- numlabels
      if (is.numeric(ref)) {
        refid <- match(labels, as.character(ref))
        inref <- !(is.na(refid))
        newlabels[inref] <- ref[refid[inref]]
      }
    }
    return(newlabels[as.integer(fac)])
}