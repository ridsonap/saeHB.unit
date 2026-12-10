#' EBLUP of the Battese-Harter-Fuller Model
#'
#' @description
#' Empirical best linear unbiased predictor (EBLUP) of small area means under the
#' basic unit-level model of Battese, Harter and Fuller (1988), with variance
#' components estimated by REML or ML and the MSE by parametric bootstrap. The
#' fit and the bootstrap run in compiled C++ code.
#'
#' @inheritParams hb_unit
#' @param popsize_var Optional name of the column of \code{Xpop} with the domain
#'   population sizes \eqn{N_d}. If given, the target is the finite population mean
#'   (see Details); if \code{NULL} (default), it is the superpopulation mean
#'   \eqn{\bar X_d'\beta + u_d}. Give it to reproduce \code{sae::eblupBHF()}.
#' @param method Fitting method: \code{"REML"} (default) or \code{"ML"}.
#' @param mse_type MSE estimator: \code{"bootstrap"} (default; parametric
#'   bootstrap of Gonzalez-Manteiga et al. (2008), as \code{sae::pbmseBHF()}) or
#'   \code{"none"}.
#' @param B Number of bootstrap replicates.
#' @param n_threads Number of OpenMP threads for the bootstrap. The result depends
#'   on \code{seed} only, not on the number of threads.
#' @param seed Seed of the bootstrap. \code{NULL} sets no seed. A fixed seed does
#'   not change the random number stream of the session.
#' @param print_result If \code{TRUE} (default), the result is printed.
#'
#' @details
#' The model is \eqn{y_{dj} = x_{dj}'\beta + u_d + e_{dj}} with
#' \eqn{u_d \sim N(0, \sigma_u^2)} and \eqn{e_{dj} \sim N(0, \sigma_e^2)}. With
#' \eqn{\gamma = \sigma_u^2 / \sigma_e^2}, \eqn{\beta} and \eqn{\sigma_e^2} are
#' profiled out, so the fit is a one-dimensional maximisation over
#' \eqn{\gamma \ge 0} (the boundary \eqn{\sigma_u^2 = 0} included) that uses only
#' within-domain cross-products and domain means. The standard errors of the
#' coefficients are from \eqn{(X'\hat V^{-1}X)^{-1}}.
#'
#' With \eqn{f_d = n_d / N_d}, the EBLUP of the mean of a sampled domain is
#' \deqn{f_d \bar y_{ds} + (\bar X_d - f_d \bar x_{ds})'\hat\beta + (1 - f_d)\hat u_d,}
#' with \eqn{\hat u_d = \hat\gamma_d (\bar y_{ds} - \bar x_{ds}'\hat\beta)} and
#' \eqn{\hat\gamma_d = \hat\sigma_u^2 / (\hat\sigma_u^2 + \hat\sigma_e^2 / n_d)};
#' without \code{popsize_var}, \eqn{f_d = 0}. Unsampled domains get the synthetic
#' estimator \eqn{\bar X_d'\hat\beta}.
#'
#' The bootstrap generates the population model with the estimated parameters,
#' refits it in each replicate and compares the EBLUP with the generated domain
#' mean, which includes the mean error of the non-sampled units when
#' \code{popsize_var} is given. Replicates run in parallel over
#' \code{n_threads}.
#'
#' @returns An object of class \code{"eblup_bhf"}, a list with
#' \describe{
#'   \item{\code{df_eblup}}{One row per domain of \code{Xpop}: \code{domain},
#'     \code{eblup}, \code{mse}, \code{rse} (\code{100 * sqrt(mse) / |eblup|}),
#'     \code{samp_size}, \code{pop_size} and \code{random_effect}.}
#'   \item{\code{estcoef}}{Coefficients, standard errors, z-statistics and p-values.}
#'   \item{\code{random_effect_var}, \code{residual_var}}{Estimates of
#'     \eqn{\sigma_u^2} and \eqn{\sigma_e^2}.}
#'   \item{\code{goodness}}{Log-likelihood (full Gaussian likelihood of the sampled
#'     units at the estimates, for REML and ML fits alike), AIC and BIC with
#'     \eqn{p + 2} parameters.}
#'   \item{\code{method}, \code{mse_type}, \code{B}, \code{convergence},
#'     \code{formula}, \code{call}}{Settings and fit status.}
#' }
#'
#' @references
#' \enumerate{
#'  \item Battese, G. E., Harter, R. M., & Fuller, W. A. (1988). An error-components
#'    model for prediction of county crop areas using survey and satellite data.
#'    \emph{Journal of the American Statistical Association}, 83(401), 28-36.
#'  \item Gonzalez-Manteiga, W., Lombardia, M. J., Molina, I., Morales, D., &
#'    Santamaria, L. (2008). Bootstrap mean squared error of a small-area EBLUP.
#'    \emph{Journal of Statistical Computation and Simulation}, 78(5), 443-462.
#'  \item Rao, J. N. K., & Molina, I. (2015). \emph{Small Area Estimation} (2nd ed.).
#'    John Wiley & Sons.
#' }
#'
#' @seealso \code{\link{hb_unit}()} for the hierarchical Bayes fit of the same model.
#' @export
#' @examples
#' Xarea <- data.frame(
#'   County = cornsoybeanmeans$CountyIndex,
#'   CornPix = cornsoybeanmeans$MeanCornPixPerSeg,
#'   SoyBeansPix = cornsoybeanmeans$MeanSoyBeansPixPerSeg,
#'   N = cornsoybeanmeans$PopnSegments
#' )
#'
#' res <- eblup_bhf(
#'   formula = CornHec ~ CornPix + SoyBeansPix,
#'   unit_data = cornsoybean,
#'   Xpop = Xarea,
#'   domain_var = "County",
#'   popsize_var = "N",
#'   B = 50,
#'   seed = 1
#' )
#' res$df_eblup
eblup_bhf <- function(
  formula,
  unit_data,
  Xpop,
  domain_var,
  popsize_var = NULL,
  popnmean_xpop = NULL,
  method = c("REML", "ML"),
  mse_type = c("bootstrap", "none"),
  B = 100,
  n_threads = 1,
  seed = NULL,
  print_result = TRUE
) {
  method <- match.arg(method)
  mse_type <- match.arg(mse_type)
  .check_count(B, "B")
  .check_count(n_threads, "n_threads")

  dat <- .prepare_unit(formula, unit_data, Xpop, domain_var, popsize_var, popnmean_xpop)
  .inform_dropped(dat$n_drop, !print_result)
  Xs <- dat$Xs
  D <- length(dat$domains)
  dom0 <- as.integer(dat$dom_idx - 1L)
  if (length(unique(dom0)) < 2) {
    cli::cli_abort("At least 2 sampled domains are needed to estimate the domain variance.")
  }
  if (length(unique(dom0)) >= nrow(Xs)) {
    cli::cli_abort("The number of sampled units must exceed the number of sampled domains.")
  }

  fit <- .bhf_fit_cpp(Xs, dat$ys, dom0, D, method == "REML", dat$Xbar, dat$Nd)

  mse <- rep(NA_real_, D)
  B_valid <- NA_integer_
  if (mse_type == "bootstrap") {
    boot <- .with_seed(seed, .pbmse_bhf_cpp(
      Xs, dom0, D, dat$Xbar, dat$Nd, fit$beta, fit$sigma2_u, fit$sigma2_e,
      as.integer(B), method == "REML", as.integer(n_threads)
    ))
    mse <- as.numeric(boot$mse)
    B_valid <- boot$B
    if (B_valid < B) {
      cli::cli_warn("{B - B_valid} of {B} bootstrap replicate{?s} failed to fit and {?was/were} left out.")
    }
  }

  eblup <- as.numeric(fit$eblup)
  df_eblup <- data.frame(
    domain = dat$pop_dom,
    eblup = eblup,
    mse = mse,
    rse = ifelse(abs(eblup) < .Machine$double.eps, NA_real_, 100 * sqrt(mse) / abs(eblup)),
    samp_size = dat$nd,
    pop_size = if (is.null(popsize_var)) NA_real_ else dat$Nd,
    random_effect = ifelse(dat$nd > 0, as.numeric(fit$u), 0)
  )
  if (any(dat$nd == 0) && print_result) {
    cli::cli_inform(c("i" = "{sum(dat$nd == 0)} domain{?s} without sampled units {?is/are} predicted synthetically."))
  }

  se <- sqrt(diag(fit$vcov))
  zval <- as.numeric(fit$beta) / se
  estcoef <- data.frame(
    beta = as.numeric(fit$beta),
    std.error = se,
    zvalue = zval,
    pvalue = 2 * stats::pnorm(abs(zval), lower.tail = FALSE),
    row.names = colnames(Xs)
  )

  out <- list(
    df_eblup = df_eblup,
    estcoef = estcoef,
    random_effect_var = fit$sigma2_u,
    residual_var = fit$sigma2_e,
    goodness = .bhf_goodness(dat$ys, Xs, as.numeric(fit$beta), dom0, fit$sigma2_u, fit$sigma2_e),
    method = method,
    mse_type = mse_type,
    B = B_valid,
    convergence = isTRUE(fit$convergence),
    formula = formula,
    call = match.call()
  )
  class(out) <- "eblup_bhf"
  if (!out$convergence) {
    cli::cli_warn("The variance ratio reached the upper end of its search range; the fit may not have converged.")
  }
  if (print_result) print(out)
  invisible(out)
}

#' Full Gaussian log-likelihood of the nested error model at the estimates, with
#' AIC and BIC (p + 2 parameters, n sampled units). Per domain
#' V_d = s2e I + s2u 11', so log|V_d| = (n_d - 1) log s2e + log(s2e + n_d s2u) and
#' r' V_d^-1 r = (sum r^2 - s2u (sum r)^2 / (s2e + n_d s2u)) / s2e.
#' @noRd
.bhf_goodness <- function(ys, Xs, beta, dom0, s2u, s2e) {
  r <- as.numeric(ys - Xs %*% beta)
  sum_r <- vapply(split(r, dom0), sum, numeric(1))
  sum_r2 <- vapply(split(r^2, dom0), sum, numeric(1))
  n_d <- vapply(split(r, dom0), length, numeric(1))
  logdet <- sum((n_d - 1) * log(s2e) + log(s2e + n_d * s2u))
  quad <- sum((sum_r2 - s2u * sum_r^2 / (s2e + n_d * s2u)) / s2e)
  n <- length(r)
  loglik <- -0.5 * (n * log(2 * pi) + logdet + quad)
  k <- ncol(Xs) + 2
  c(loglikelihood = loglik, AIC = -2 * loglik + 2 * k, BIC = -2 * loglik + k * log(n))
}
