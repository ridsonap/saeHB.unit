#' Hierarchical Bayes Estimation of the Battese-Harter-Fuller Model
#'
#' @description
#' Fits the basic unit-level model of Battese, Harter and Fuller (1988) by
#' full Bayesian inference with Stan (through \pkg{cmdstanr}) and returns the
#' posterior of the small area means.
#'
#' @param formula A two-sided formula for the fixed effects, for example
#'   \code{y ~ x1 + x2}. Units with a missing response are left out of the fit.
#' @param unit_data A data frame of the sampled units, with the variables in
#'   \code{formula} and the domain identifier \code{domain_var}.
#' @param Xpop A data frame with one row per domain (sampled or not): the domain
#'   identifier, the population means of the covariates under the names used in
#'   \code{formula}, and optionally the population size \code{popsize_var}. Domains
#'   of \code{Xpop} without sampled units are predicted from the model. The output
#'   follows the row order of \code{Xpop}.
#' @param domain_var Name of the domain identifier column in \code{unit_data} and
#'   \code{Xpop}, as a string or a one-sided formula (\code{~County}). Numeric or
#'   character identifiers in any order are matched between the two data sets.
#' @param popsize_var Optional name of the column of \code{Xpop} with the domain
#'   population sizes \eqn{N_d}. If given, the target is the finite population mean
#'   (see Details); if \code{NULL} (default), it is the superpopulation mean
#'   \eqn{\bar X_d'\beta + u_d}.
#' @param popnmean_xpop Optional matrix of the population means of the columns of
#'   the design matrix (one row per row of \code{Xpop}, with or without the
#'   intercept). Needed when the formula has terms that are not linear in the
#'   variables of \code{Xpop}, such as factors or \code{log(x)}: the mean of
#'   \code{log(x)} is not \code{log} of the mean of \code{x}.
#' @param prior Prior distributions, from \code{\link{bhf_prior}()}. The default
#'   is weakly informative and scaled to the data.
#' @param chains,iter_warmup,iter_sampling,thin Number of Markov chains, of warmup
#'   iterations and of post-warmup iterations per chain, and the thinning interval.
#'   Warmup draws are discarded.
#' @param parallel_chains Number of chains run in parallel.
#' @param adapt_delta Target acceptance rate of the NUTS sampler.
#' @param seed Seed of the sampler (default 1). \code{NULL} draws a random seed.
#' @param quiet If \code{TRUE} (default), compilation and sampling messages are
#'   suppressed.
#' @param plot If \code{TRUE}, trace and density plots of the coefficients and
#'   variance components are drawn (see \code{\link{autoplot.saehb}()}).
#' @param print_result If \code{TRUE} (default), the result is printed.
#' @param ... Further arguments to the \code{$sample()} method of a
#'   \code{cmdstanr} model, for example \code{max_treedepth}.
#' @param data_unit,data_area,domain `r lifecycle::badge("deprecated")` Use
#'   \code{unit_data}, \code{Xpop} and \code{domain_var}.
#' @param iter.update,coef,var.coef,tau.u `r lifecycle::badge("deprecated")`
#'   Ignored. Version 0.1.0 re-ran the sampler \code{iter.update} times, each time
#'   using the posterior as the next prior, starting from \code{coef},
#'   \code{var.coef} and \code{tau.u}. This uses the data more than once and
#'   understates the posterior uncertainty, so it was removed; set priors with
#'   \code{prior}.
#' @param iter.mcmc,burn.in `r lifecycle::badge("deprecated")` Use
#'   \code{iter_sampling} and \code{iter_warmup}; \code{iter.mcmc} was the total
#'   number of iterations including \code{burn.in}.
#'
#' @details
#' The model for unit \eqn{j} of domain \eqn{d} is
#' \deqn{y_{dj} = x_{dj}'\beta + u_d + e_{dj}, \quad u_d \sim N(0, \sigma_u^2),
#'   \quad e_{dj} \sim N(0, \sigma_e^2),}
#' with independent effects and errors (Battese et al., 1988; Rao and Molina, 2015,
#' Chapter 7). The default priors are described in \code{\link{bhf_prior}()}.
#'
#' Without \code{popsize_var}, \code{hb} is the posterior mean of
#' \eqn{\mu_d = \bar X_d'\beta + u_d}. With it, \code{hb} is the posterior mean of
#' the finite population mean
#' \deqn{\bar Y_d = \{n_d \bar y_{ds} + (N_d - n_d)(\bar x_{dr}'\beta + u_d +
#'   \bar e_{dr})\} / N_d,}
#' where \eqn{\bar x_{dr} = (N_d \bar X_d - n_d \bar x_{ds}) / (N_d - n_d)} is the
#' mean of the non-sampled units and \eqn{\bar e_{dr} \sim N(0, \sigma_e^2/(N_d -
#' n_d))} their mean error, drawn for each posterior draw. For unsampled domains
#' \eqn{n_d = 0} and \eqn{u_d} is drawn from \eqn{N(0, \sigma_u^2)}. When the
#' sampling fractions \eqn{n_d/N_d} are small the two targets nearly coincide.
#'
#' The model is fitted with the No-U-Turn sampler of Stan. The covariates are
#' centred at their sample means and the domain effects are non-centred, which
#' improves sampling; the coefficients are reported on the original scale.
#' \code{convergence} is \code{TRUE} when the largest split R-hat is below 1.01 and
#' there are no divergent transitions; otherwise a warning is given.
#'
#' The Stan program is compiled once, on first use, into
#' \code{tools::R_user_dir("saeHB.unit", "cache")}.
#'
#' @returns An object of class \code{c("hb_unit", "saehb")}, a list with
#' \describe{
#'   \item{\code{df_hb}}{One row per domain of \code{Xpop}: \code{domain}, \code{hb}
#'     (posterior mean), \code{sd} (posterior SD), \code{mse} (\code{sd^2}),
#'     \code{rse} (\code{100 * sd / |hb|}), \code{ci_lower} and \code{ci_upper}
#'     (2.5\% and 97.5\% quantiles), \code{samp_size}, \code{pop_size},
#'     \code{random_effect} (posterior mean of \eqn{u_d}), \code{rhat} and
#'     \code{ess_bulk}.}
#'   \item{\code{estcoef}}{Posterior summary of the regression coefficients.}
#'   \item{\code{hyperpar}}{Posterior summary of \eqn{\sigma_u^2} and \eqn{\sigma_e^2}.}
#'   \item{\code{random_effect_var}, \code{residual_var}}{Posterior means of
#'     \eqn{\sigma_u^2} and \eqn{\sigma_e^2}.}
#'   \item{\code{prior}}{The priors used, with the data-based scales filled in.}
#'   \item{\code{diagnostics}, \code{convergence}}{Sampler diagnostics.}
#'   \item{\code{draws}}{Posterior draws (a \code{posterior::draws_array}) of the
#'     coefficients and variance components.}
#'   \item{\code{fit}}{The \code{CmdStanMCMC} object. Its draws are read from
#'     temporary files; use \code{fit$save_object()} to keep them beyond the
#'     session.}
#'   \item{\code{Est}, \code{coefficient}, \code{refVar}}{The results in the layout
#'     of version 0.1.0, kept for compatibility.}
#'   \item{\code{formula}, \code{call}}{The model formula and the call.}
#' }
#'
#' @references
#' \enumerate{
#'  \item Battese, G. E., Harter, R. M., & Fuller, W. A. (1988). An error-components
#'    model for prediction of county crop areas using survey and satellite data.
#'    \emph{Journal of the American Statistical Association}, 83(401), 28-36.
#'  \item Rao, J. N. K., & Molina, I. (2015). \emph{Small Area Estimation} (2nd ed.).
#'    John Wiley & Sons.
#'  \item Carpenter, B., et al. (2017). Stan: A probabilistic programming language.
#'    \emph{Journal of Statistical Software}, 76(1).
#' }
#'
#' @seealso \code{\link{eblup_bhf}()} for the EBLUP of the same model,
#'   \code{\link{bhf_prior}()} for the priors.
#'
#' @export
#'
#' @examplesIf requireNamespace("cmdstanr", quietly = TRUE) && !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))
#' \donttest{
#' Xarea <- data.frame(
#'   County = cornsoybeanmeans$CountyIndex,
#'   CornPix = cornsoybeanmeans$MeanCornPixPerSeg,
#'   SoyBeansPix = cornsoybeanmeans$MeanSoyBeansPixPerSeg,
#'   N = cornsoybeanmeans$PopnSegments
#' )
#'
#' corn_model <- hb_unit(
#'   formula = CornHec ~ SoyBeansPix + CornPix,
#'   unit_data = cornsoybean,
#'   Xpop = Xarea,
#'   domain_var = "County",
#'   popsize_var = "N"
#' )
#' corn_model$df_hb
#' }
hb_unit <- function(
  formula,
  unit_data,
  Xpop,
  domain_var,
  popsize_var = NULL,
  popnmean_xpop = NULL,
  prior = bhf_prior(),
  chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  thin = 1,
  parallel_chains = getOption("mc.cores", 1L),
  adapt_delta = 0.95,
  seed = 1,
  quiet = TRUE,
  plot = FALSE,
  print_result = TRUE,
  ...,
  data_unit = lifecycle::deprecated(),
  data_area = lifecycle::deprecated(),
  domain = lifecycle::deprecated(),
  iter.update = lifecycle::deprecated(),
  iter.mcmc = lifecycle::deprecated(),
  burn.in = lifecycle::deprecated(),
  coef = lifecycle::deprecated(),
  var.coef = lifecycle::deprecated(),
  tau.u = lifecycle::deprecated()
) {
  # --- deprecated arguments of version 0.1.0 ---
  if (lifecycle::is_present(data_unit)) {
    lifecycle::deprecate_warn("0.2.0", "hb_unit(data_unit)", "hb_unit(unit_data)")
    unit_data <- data_unit
  }
  if (lifecycle::is_present(data_area)) {
    lifecycle::deprecate_warn("0.2.0", "hb_unit(data_area)", "hb_unit(Xpop)")
    Xpop <- data_area
  }
  if (lifecycle::is_present(domain)) {
    lifecycle::deprecate_warn("0.2.0", "hb_unit(domain)", "hb_unit(domain_var)")
    domain_var <- domain
  }
  for (arg in c("iter.update", "coef", "var.coef", "tau.u")) {
    if (lifecycle::is_present(get(arg))) {
      lifecycle::deprecate_warn(
        "0.2.0", paste0("hb_unit(", arg, ")"),
        details = paste(
          "The iterative prior updating of version 0.1.0 reused the data and was removed;",
          "the argument is ignored. Set priors with `prior = bhf_prior()`."
        )
      )
    }
  }
  if (lifecycle::is_present(burn.in)) {
    lifecycle::deprecate_warn("0.2.0", "hb_unit(burn.in)", "hb_unit(iter_warmup)")
    iter_warmup <- burn.in
  }
  if (lifecycle::is_present(iter.mcmc)) {
    lifecycle::deprecate_warn(
      "0.2.0", "hb_unit(iter.mcmc)", "hb_unit(iter_sampling)",
      details = "`iter_sampling` counts the iterations after warmup only."
    )
    iter_sampling <- iter.mcmc - iter_warmup
  }
  if (missing(unit_data) || missing(Xpop) || missing(domain_var)) {
    cli::cli_abort("{.arg unit_data}, {.arg Xpop} and {.arg domain_var} are required.")
  }
  if (!inherits(prior, "bhf_prior")) {
    cli::cli_abort("{.arg prior} must be created with {.fn bhf_prior}.")
  }
  .check_count(chains, "chains")
  .check_count(iter_warmup, "iter_warmup", min = 0)
  .check_count(iter_sampling, "iter_sampling")
  .check_count(thin, "thin")
  if (!is.numeric(adapt_delta) || length(adapt_delta) != 1 || adapt_delta <= 0 || adapt_delta >= 1) {
    cli::cli_abort("{.arg adapt_delta} must be a number strictly between 0 and 1.")
  }
  .check_cmdstan()

  # --- data ---
  dat <- .prepare_unit(formula, unit_data, Xpop, domain_var, popsize_var, popnmean_xpop)
  .inform_dropped(dat$n_drop, quiet)
  Xs <- dat$Xs
  ys <- dat$ys
  p <- ncol(Xs)
  D <- length(dat$domains)
  if (stats::sd(ys) == 0) cli::cli_abort("The response is constant in the sampled units.")

  icol <- match("(Intercept)", colnames(Xs), nomatch = 0L)
  xc <- if (icol > 0) colMeans(Xs) else rep(0, p)
  if (icol > 0) xc[icol] <- 0
  Xcen <- sweep(Xs, 2, xc)

  # sample means of the sampled domains (0 for unsampled ones)
  nd <- dat$nd
  sampled <- sort(unique(dat$dom_idx))
  ybar_s <- numeric(D)
  xbar_s <- matrix(0, D, p)
  ybar_s[sampled] <- rowsum(ys, dat$dom_idx, reorder = TRUE)[, 1] / nd[sampled]
  xbar_s[sampled, ] <- rowsum(Xs, dat$dom_idx, reorder = TRUE) / nd[sampled]

  pr <- .resolve_prior(prior, ys, Xs, icol)
  fpc <- !is.null(popsize_var)

  stan_data <- list(
    n = nrow(Xs), p = p, D = D,
    X = Xcen, y = ys, dom = as.integer(dat$dom_idx),
    xc = as.numeric(xc), icol = as.integer(icol),
    Xbar = dat$Xbar,
    fpc = as.integer(fpc),
    nd = as.numeric(nd),
    Nd = if (fpc) dat$Nd else as.numeric(nd),
    ybar_s = ybar_s,
    xbar_s = xbar_s,
    beta_mean = pr$beta_mean, beta_sd = pr$beta_sd,
    sigma_u_scale = pr$sigma_u_scale, sigma_e_scale = pr$sigma_e_scale
  )

  # --- sampling ---
  mod <- .bhf_stan_model(quiet = quiet)
  sample_args <- utils::modifyList(
    list(
      data = stan_data,
      seed = seed,
      chains = chains,
      parallel_chains = parallel_chains,
      iter_warmup = iter_warmup,
      iter_sampling = iter_sampling,
      thin = thin,
      adapt_delta = adapt_delta,
      refresh = if (quiet) 0 else max(1, (iter_warmup + iter_sampling) %/% 10),
      show_messages = !quiet
    ),
    list(...)
  )
  run <- function() do.call(mod$sample, sample_args)
  fit <- if (quiet) suppressMessages(run()) else run()

  # --- summaries ---
  coef_names <- colnames(Xs)
  summ <- function(vars) {
    s <- fit$summary(
      variables = vars,
      mean = mean, sd = stats::sd,
      ~ stats::quantile(.x, probs = c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE),
      rhat = posterior::rhat, ess_bulk = posterior::ess_bulk, ess_tail = posterior::ess_tail
    )
    s <- as.data.frame(s)
    names(s)[4:8] <- c("q2.5", "q25", "q50", "q75", "q97.5")
    s
  }
  s_beta <- summ("beta")
  s_hyp <- summ(c("sigma2_u", "sigma2_e"))
  s_mu <- summ("mu")
  s_u <- summ("u")

  estcoef <- data.frame(
    mean = s_beta$mean, sd = s_beta$sd,
    ci_lower = s_beta$q2.5, median = s_beta$q50, ci_upper = s_beta$q97.5,
    rhat = s_beta$rhat, ess_bulk = s_beta$ess_bulk, ess_tail = s_beta$ess_tail,
    row.names = coef_names
  )
  hyperpar <- data.frame(
    mean = s_hyp$mean, sd = s_hyp$sd,
    ci_lower = s_hyp$q2.5, median = s_hyp$q50, ci_upper = s_hyp$q97.5,
    rhat = s_hyp$rhat, ess_bulk = s_hyp$ess_bulk, ess_tail = s_hyp$ess_tail,
    row.names = c("sigma2_u", "sigma2_e")
  )

  df_hb <- data.frame(
    domain = dat$pop_dom,
    hb = s_mu$mean,
    sd = s_mu$sd,
    mse = s_mu$sd^2,
    rse = ifelse(abs(s_mu$mean) < .Machine$double.eps, NA_real_, 100 * s_mu$sd / abs(s_mu$mean)),
    ci_lower = s_mu$q2.5,
    ci_upper = s_mu$q97.5,
    samp_size = nd,
    pop_size = if (fpc) dat$Nd else NA_real_,
    random_effect = s_u$mean,
    rhat = s_mu$rhat,
    ess_bulk = s_mu$ess_bulk
  )

  # --- diagnostics ---
  diag <- fit$diagnostic_summary(quiet = TRUE)
  all_rhat <- c(s_beta$rhat, s_hyp$rhat, s_mu$rhat)
  diagnostics <- list(
    rhat_max = max(all_rhat, na.rm = TRUE),
    ess_bulk_min = min(c(s_beta$ess_bulk, s_hyp$ess_bulk, s_mu$ess_bulk), na.rm = TRUE),
    num_divergent = sum(diag$num_divergent),
    num_max_treedepth = sum(diag$num_max_treedepth),
    ebfmi = diag$ebfmi
  )
  convergence <- diagnostics$rhat_max < 1.01 && diagnostics$num_divergent == 0
  if (!convergence) {
    cli::cli_warn(c(
      "The sampler may not have converged.",
      "i" = "Largest R-hat {round(diagnostics$rhat_max, 3)}, {diagnostics$num_divergent} divergent transition{?s}.",
      "i" = "Increase {.arg iter_warmup}/{.arg iter_sampling} or {.arg adapt_delta}."
    ))
  }

  draws <- fit$draws(variables = c("beta", "sigma2_u", "sigma2_e"))
  posterior::variables(draws) <- c(coef_names, "sigma2_u", "sigma2_e")

  # --- layout of version 0.1.0 ---
  Est <- data.frame(
    s_mu$mean, s_mu$sd, s_mu$q2.5, s_mu$q25, s_mu$q50, s_mu$q75, s_mu$q97.5,
    row.names = dat$domains
  )
  colnames(Est) <- c("MEAN", "SD", "2.5%", "25%", "50%", "75%", "97.5%")
  coefficient <- data.frame(
    s_beta$mean, s_beta$sd, s_beta$q2.5, s_beta$q25, s_beta$q50, s_beta$q75, s_beta$q97.5,
    row.names = coef_names
  )
  colnames(coefficient) <- c("Mean", "SD", "2.5%", "25%", "50%", "75%", "97.5%")

  out <- list(
    df_hb = df_hb,
    estcoef = estcoef,
    hyperpar = hyperpar,
    random_effect_var = hyperpar["sigma2_u", "mean"],
    residual_var = hyperpar["sigma2_e", "mean"],
    prior = pr,
    diagnostics = diagnostics,
    convergence = convergence,
    draws = draws,
    fit = fit,
    Est = Est,
    coefficient = coefficient,
    refVar = hyperpar["sigma2_u", "mean"],
    formula = formula,
    call = match.call()
  )
  class(out) <- c("hb_unit", "saehb")

  if (plot) autoplot(out)
  if (print_result) print(out)
  invisible(out)
}

#' Priors of the hierarchical Bayes BHF model
#'
#' Sets the priors used by \code{\link{hb_unit}()}. Arguments left \code{NULL}
#' are filled in from the data when the model is fitted.
#'
#' @param beta_mean Prior means of the regression coefficients: a number, or a
#'   vector with one value per column of the design matrix.
#' @param beta_sd Prior standard deviations of the regression coefficients: a
#'   number or a vector as \code{beta_mean}. \code{NULL} (default) sets
#'   \eqn{10 s_y / s_{x_k}} for a covariate with sample SD \eqn{s_{x_k}} and
#'   \eqn{10 \sqrt{\bar y^2 + s_y^2}} for the intercept, where \eqn{\bar y} and
#'   \eqn{s_y} are the sample mean and SD of the response.
#' @param sigma_u_scale,sigma_e_scale Scales of the half-normal priors of the
#'   standard deviations \eqn{\sigma_u} and \eqn{\sigma_e}. \code{NULL} (default)
#'   sets \eqn{s_y}.
#'
#' @details
#' The coefficients have independent normal priors, the standard deviations
#' half-normal priors. The intercept prior applies to the intercept of the
#' covariates centred at their sample means, that is to the expected response at
#' the mean covariate values, as in \pkg{brms} and \pkg{rstanarm}; it is reported
#' on the original scale.
#'
#' The default scales make the priors invariant to the units of the variables and
#' weakly informative: a coefficient 10 SDs of the response per SD of its
#' covariate, or a domain or unit SD many times \eqn{s_y}, is unlikely a priori.
#' The half-normal prior on the standard deviation follows Gelman (2006), who
#' advises against the \eqn{Gamma(\epsilon, \epsilon)} prior on the precision used
#' by version 0.1.0. With few domains the posterior of \eqn{\sigma_u^2} depends on
#' its prior; check the sensitivity with other values of \code{sigma_u_scale}.
#'
#' @references
#' Gelman, A. (2006). Prior distributions for variance parameters in hierarchical
#' models. \emph{Bayesian Analysis}, 1(3), 515-534.
#'
#' @returns An object of class \code{"bhf_prior"}.
#' @export
#' @examples
#' bhf_prior()
#' bhf_prior(sigma_u_scale = 10)
bhf_prior <- function(beta_mean = 0, beta_sd = NULL, sigma_u_scale = NULL, sigma_e_scale = NULL) {
  chk_pos <- function(x, arg) {
    if (!is.null(x) && (!is.numeric(x) || anyNA(x) || any(x <= 0))) {
      cli::cli_abort("{.arg {arg}} must be positive numbers.")
    }
  }
  if (!is.numeric(beta_mean) || anyNA(beta_mean)) cli::cli_abort("{.arg beta_mean} must be numeric.")
  chk_pos(beta_sd, "beta_sd")
  chk_pos(sigma_u_scale, "sigma_u_scale")
  chk_pos(sigma_e_scale, "sigma_e_scale")
  for (x in list(sigma_u_scale, sigma_e_scale)) {
    if (!is.null(x) && length(x) != 1) cli::cli_abort("The sigma scales must be single numbers.")
  }
  structure(
    list(beta_mean = beta_mean, beta_sd = beta_sd, sigma_u_scale = sigma_u_scale, sigma_e_scale = sigma_e_scale),
    class = "bhf_prior"
  )
}

#' @export
print.bhf_prior <- function(x, ...) {
  fmt <- function(v, default) if (is.null(v)) default else paste(format(v, digits = 4), collapse = ", ")
  cli::cli_text("Priors of the BHF model")
  cli::cli_ul(c(
    paste0("beta ~ N(", fmt(x$beta_mean, "0"), ", sd = ", fmt(x$beta_sd, "data-based"), ")"),
    paste0("sigma_u ~ half-normal(", fmt(x$sigma_u_scale, "sd(y)"), ")"),
    paste0("sigma_e ~ half-normal(", fmt(x$sigma_e_scale, "sd(y)"), ")")
  ))
  invisible(x)
}

#' Fill in the data-based scales of a bhf_prior
#' @noRd
.resolve_prior <- function(prior, ys, Xs, icol) {
  p <- ncol(Xs)
  s_y <- stats::sd(ys)
  rms_y <- sqrt(mean(ys)^2 + s_y^2)
  recycle <- function(v, arg) {
    if (length(v) == 1) return(rep(as.numeric(v), p))
    if (length(v) != p) {
      cli::cli_abort("{.arg {arg}} must have length 1 or {p} (the number of coefficients: {colnames(Xs)}).")
    }
    if (!is.null(names(v))) {
      if (!setequal(names(v), colnames(Xs))) {
        cli::cli_abort("The names of {.arg {arg}} must be the coefficient names: {colnames(Xs)}.")
      }
      v <- v[colnames(Xs)]
    }
    as.numeric(v)
  }
  beta_mean <- recycle(prior$beta_mean, "beta_mean")
  if (is.null(prior$beta_sd)) {
    s_x <- apply(Xs, 2, stats::sd)
    beta_sd <- numeric(p)
    for (k in seq_len(p)) {
      if (k == icol) {
        beta_sd[k] <- 10 * rms_y
      } else if (s_x[k] > 0) {
        beta_sd[k] <- 10 * s_y / s_x[k]
      } else {
        # a constant column in a model without intercept acts as one
        beta_sd[k] <- 10 * rms_y / abs(Xs[1, k])
      }
    }
  } else {
    beta_sd <- recycle(prior$beta_sd, "beta_sd")
  }
  names(beta_mean) <- names(beta_sd) <- colnames(Xs)
  structure(
    list(
      beta_mean = beta_mean,
      beta_sd = beta_sd,
      sigma_u_scale = if (is.null(prior$sigma_u_scale)) s_y else prior$sigma_u_scale,
      sigma_e_scale = if (is.null(prior$sigma_e_scale)) s_y else prior$sigma_e_scale
    ),
    class = "bhf_prior"
  )
}

#' Check a positive whole number argument
#' @noRd
.check_count <- function(x, arg, min = 1) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < min || x != round(x)) {
    cli::cli_abort("{.arg {arg}} must be a whole number of at least {min}.")
  }
  invisible(TRUE)
}
