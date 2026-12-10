fit_hb <- function(units = cornsoybean, xpop = corn_xpop(), ...) {
  hb_unit(
    CornHec ~ CornPix + SoyBeansPix, units, xpop, "County",
    print_result = FALSE, ...
  )
}

test_that("bhf_prior() validates and fills in data-based scales", {
  expect_error(bhf_prior(beta_sd = -1), "positive")
  expect_error(bhf_prior(sigma_u_scale = c(1, 2)), "single")
  d <- saeHB.unit:::.prepare_unit(CornHec ~ CornPix + SoyBeansPix, cornsoybean, corn_xpop(), "County")
  pr <- saeHB.unit:::.resolve_prior(bhf_prior(), d$ys, d$Xs, 1L)
  s_y <- sd(cornsoybean$CornHec)
  expect_equal(pr$sigma_u_scale, s_y)
  expect_equal(pr$beta_sd[["CornPix"]], 10 * s_y / sd(cornsoybean$CornPix))
  expect_error(saeHB.unit:::.resolve_prior(bhf_prior(beta_mean = 1:2), d$ys, d$Xs, 1L), "length 1 or 3")
})

test_that("hb_unit() agrees with the EBLUP on cornsoybean", {
  skip_if_no_cmdstan()
  hb <- fit_hb(popsize_var = "N")
  eb <- eblup_bhf(
    CornHec ~ CornPix + SoyBeansPix, cornsoybean, corn_xpop(), "County", "N",
    mse_type = "none", print_result = FALSE
  )
  # posterior means within 0.3 posterior SD of the EBLUP
  expect_true(all(abs(hb$df_hb$hb - eb$df_eblup$eblup) / hb$df_hb$sd < 0.3))
  expect_equal(hb$estcoef$mean, eb$estcoef$beta, tolerance = 0.1)
  expect_true(hb$convergence)
  expect_s3_class(hb, "saehb")
  expect_named(
    hb$df_hb,
    c(
      "domain", "hb", "sd", "mse", "rse", "ci_lower", "ci_upper", "samp_size",
      "pop_size", "random_effect", "rhat", "ess_bulk"
    )
  )
  # warmup draws are excluded: chains x iter_sampling draws are kept
  expect_equal(posterior::ndraws(hb$draws), 4 * 1000)
  expect_equal(rownames(hb$Est), as.character(1:12))
})

test_that("hb_unit() does not depend on row order or domain codes", {
  skip_if_no_cmdstan()
  base <- fit_hb()
  sh <- corn_shuffled()
  shuf <- fit_hb(sh$units, sh$xpop)
  expect_equal(shuf$df_hb$domain, sh$xpop$County)
  m <- match(paste0("c", 1:12), shuf$df_hb$domain)
  expect_true(all(abs(shuf$df_hb$hb[m] - base$df_hb$hb) / base$df_hb$sd < 0.15))
})

test_that("hb_unit() predicts unsampled domains", {
  skip_if_no_cmdstan()
  units <- cornsoybean
  units$CornHec[units$County == 12] <- NA
  expect_message(hb <- fit_hb(units, popsize_var = "N", quiet = FALSE, refresh = 0), "missing response")
  row12 <- hb$df_hb$domain == 12
  expect_equal(hb$df_hb$samp_size[row12], 0)
  expect_true(hb$df_hb$sd[row12] > max(hb$df_hb$sd[!row12]))
})

test_that("arguments of version 0.1.0 still work with deprecation warnings", {
  skip_if_no_cmdstan()
  res <- warning_classes(hb_unit(
    CornHec ~ CornPix + SoyBeansPix,
    data_unit = cornsoybean, data_area = corn_xpop(), domain = "County",
    print_result = FALSE
  ))
  expect_equal(res$deprecated, 3)
  expect_equal(nrow(res$value$df_hb), 12)

  res <- warning_classes(fit_hb(iter.update = 5, coef = c(0, 0, 0), var.coef = c(1, 1, 1), tau.u = 1))
  expect_equal(res$deprecated, 4)
  # the old starting values are ignored, not used as priors
  expect_equal(res$value$prior$sigma_u_scale, sd(cornsoybean$CornHec))

  res <- warning_classes(fit_hb(iter.mcmc = 1500, burn.in = 500))
  expect_equal(res$deprecated, 2)
  expect_equal(posterior::ndraws(res$value$draws), 4 * 1000)
})

test_that("hb_unit() validates its arguments", {
  expect_error(fit_hb(chains = 0), "whole number")
  expect_error(fit_hb(adapt_delta = 1), "between 0 and 1")
  expect_error(fit_hb(prior = list()), "bhf_prior")
})
