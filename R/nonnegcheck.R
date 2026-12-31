nonnegcheck <- 
  function(constraint) 
{
    nonnegs <- c("nonneg", "pernon", "smonon", "smpeno", "ortnon", "monnon", 
                 "mosmno", "uninon", "unpeno", "unsmno", "unsmpn")
    return(constraint %in% nonnegs)
}