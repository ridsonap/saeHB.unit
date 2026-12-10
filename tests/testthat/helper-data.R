corn_xpop <- function() {
  data.frame(
    County = cornsoybeanmeans$CountyIndex,
    CornPix = cornsoybeanmeans$MeanCornPixPerSeg,
    SoyBeansPix = cornsoybeanmeans$MeanSoyBeansPixPerSeg,
    N = cornsoybeanmeans$PopnSegments
  )
}

# Same data with character domain codes and rows of both data sets shuffled
corn_shuffled <- function() {
  set.seed(42)
  units <- cornsoybean[sample(nrow(cornsoybean)), ]
  units$County <- paste0("c", units$County)
  xpop <- corn_xpop()
  xpop$County <- paste0("c", xpop$County)
  list(units = units, xpop = xpop[sample(nrow(xpop)), ])
}

skip_if_no_cmdstan <- function() {
  skip_on_cran()
  skip_if_not(saeHB.unit:::.cmdstan_available(), "cmdstanr/CmdStan not available")
}

# Evaluate expr and return the classes of the warnings it gave (muffled)
warning_classes <- function(expr) {
  cls <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    cls[[length(cls) + 1]] <<- class(w)
    invokeRestart("muffleWarning")
  })
  list(value = value, deprecated = sum(vapply(cls, function(x) "lifecycle_warning_deprecated" %in% x, logical(1))))
}
