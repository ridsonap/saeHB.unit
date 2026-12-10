#' Print a fitted unit-level model
#'
#' @param x A fitted model from \code{\link{hb_unit}()} or \code{\link{eblup_bhf}()}.
#' @param n Number of domains to show.
#' @param ... Not used.
#' @returns \code{x}, invisibly.
#' @examples
#' Xarea <- data.frame(
#'   County = cornsoybeanmeans$CountyIndex,
#'   CornPix = cornsoybeanmeans$MeanCornPixPerSeg,
#'   SoyBeansPix = cornsoybeanmeans$MeanSoyBeansPixPerSeg,
#'   N = cornsoybeanmeans$PopnSegments
#' )
#' res <- eblup_bhf(
#'   formula = CornHec ~ CornPix + SoyBeansPix,
#'   unit_data = cornsoybean,
#'   Xpop = Xarea,
#'   domain_var = "County",
#'   popsize_var = "N",
#'   mse_type = "none",
#'   print_result = FALSE
#' )
#' print(res, n = 5)
#' @name print.hb_unit
#' @export
print.hb_unit <- function(x, n = 10, ...) {
  cli::cli_h1("Hierarchical Bayes Battese-Harter-Fuller model")
  cli::cli_text("Formula: {.code {deparse(x$formula)}}")
  cli::cli_h2("Coefficients (posterior)")
  print(round(x$estcoef[, c("mean", "sd", "ci_lower", "ci_upper", "rhat", "ess_bulk")], 4))
  cli::cli_h2("Variance components (posterior)")
  print(round(x$hyperpar[, c("mean", "sd", "ci_lower", "median", "ci_upper")], 4))
  cli::cli_h2("Diagnostics")
  d <- x$diagnostics
  cli::cli_text(
    "Largest R-hat {round(d$rhat_max, 3)}, smallest bulk ESS {round(d$ess_bulk_min)}, ",
    "{d$num_divergent} divergent transition{?s}."
  )
  cli::cli_h2("Domain estimates")
  print(utils::head(x$df_hb[, c("domain", "hb", "sd", "rse", "ci_lower", "ci_upper", "samp_size")], n))
  if (nrow(x$df_hb) > n) cli::cli_text("{.emph ... {nrow(x$df_hb) - n} more domain{?s} in {.code $df_hb}}")
  invisible(x)
}

#' @rdname print.hb_unit
#' @export
print.eblup_bhf <- function(x, n = 10, ...) {
  cli::cli_h1("EBLUP of the Battese-Harter-Fuller model ({x$method})")
  cli::cli_text("Formula: {.code {deparse(x$formula)}}")
  cli::cli_h2("Coefficients")
  stats::printCoefmat(as.matrix(x$estcoef), P.values = TRUE, has.Pvalue = TRUE)
  cli::cli_h2("Variance components")
  cli::cli_text("sigma2_u = {signif(x$random_effect_var, 5)}, sigma2_e = {signif(x$residual_var, 5)}")
  cli::cli_text(
    "logLik = {round(x$goodness[['loglikelihood']], 3)}, AIC = {round(x$goodness[['AIC']], 3)}, ",
    "BIC = {round(x$goodness[['BIC']], 3)}"
  )
  cli::cli_h2("Domain estimates")
  print(utils::head(x$df_eblup[, c("domain", "eblup", "mse", "rse", "samp_size")], n))
  if (nrow(x$df_eblup) > n) cli::cli_text("{.emph ... {nrow(x$df_eblup) - n} more domain{?s} in {.code $df_eblup}}")
  invisible(x)
}

#' Summary of a hierarchical Bayes unit-level model
#'
#' @param object A fitted model from \code{\link{hb_unit}()}.
#' @param ... Not used.
#' @returns The posterior summary of the regression coefficients (\code{object$estcoef}),
#'   printed and returned invisibly.
#' @examplesIf requireNamespace("cmdstanr", quietly = TRUE) && !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))
#' \donttest{
#' Xarea <- data.frame(
#'   County = cornsoybeanmeans$CountyIndex,
#'   CornPix = cornsoybeanmeans$MeanCornPixPerSeg,
#'   SoyBeansPix = cornsoybeanmeans$MeanSoyBeansPixPerSeg,
#'   N = cornsoybeanmeans$PopnSegments
#' )
#' corn_model <- hb_unit(
#'   formula = CornHec ~ CornPix + SoyBeansPix,
#'   unit_data = cornsoybean,
#'   Xpop = Xarea,
#'   domain_var = "County",
#'   popsize_var = "N",
#'   print_result = FALSE
#' )
#' summary(corn_model)
#' }
#' @export
summary.saehb <- function(object, ...) {
  print(object$estcoef)
  invisible(object$estcoef)
}

#' Trace and density plots of a hierarchical Bayes unit-level model
#'
#' Draws, for each regression coefficient and variance component, the trace of
#' every chain and the posterior density.
#'
#' @param object A fitted model from \code{\link{hb_unit}()}.
#' @param ... Not used.
#' @returns \code{NULL}, invisibly; called for its plots.
#' @examplesIf requireNamespace("cmdstanr", quietly = TRUE) && !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))
#' \donttest{
#' Xarea <- data.frame(
#'   County = cornsoybeanmeans$CountyIndex,
#'   CornPix = cornsoybeanmeans$MeanCornPixPerSeg,
#'   SoyBeansPix = cornsoybeanmeans$MeanSoyBeansPixPerSeg,
#'   N = cornsoybeanmeans$PopnSegments
#' )
#' corn_model <- hb_unit(
#'   formula = CornHec ~ CornPix + SoyBeansPix,
#'   unit_data = cornsoybean,
#'   Xpop = Xarea,
#'   domain_var = "County",
#'   popsize_var = "N",
#'   print_result = FALSE
#' )
#' autoplot(corn_model)
#' }
#' @export
autoplot.saehb <- function(object, ...) {
  draws <- object$draws
  vars <- posterior::variables(draws)
  arr <- unclass(posterior::as_draws_array(draws))
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::par(mfrow = c(min(length(vars), 4), 2), mar = c(3, 3, 2, 1))
  for (v in vars) {
    m <- arr[, , v, drop = TRUE]
    if (is.null(dim(m))) m <- matrix(m, ncol = 1)
    graphics::matplot(m, type = "l", lty = 1, main = paste("Trace of", v), xlab = "", ylab = "")
    graphics::plot(stats::density(as.numeric(m)), main = paste("Density of", v), xlab = "", ylab = "")
  }
  invisible(NULL)
}

#' Generic autoplot
#'
#' @param object An object to plot.
#' @param ... Further arguments to methods.
#' @returns Depends on the method.
#' @seealso \code{\link{autoplot.saehb}} for the method of this package.
#' @export
autoplot <- function(object, ...) {
  UseMethod("autoplot")
}
