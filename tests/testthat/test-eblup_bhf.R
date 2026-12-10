fit_corn <- function(...) {
  eblup_bhf(
    CornHec ~ CornPix + SoyBeansPix, cornsoybean, corn_xpop(), "County",
    print_result = FALSE, ...
  )
}

test_that("eblup_bhf() reproduces sae::eblupBHF() (REML and ML)", {
  skip_if_not_installed("sae")
  xpop <- corn_xpop()
  for (m in c("REML", "ML")) {
    ours <- fit_corn(popsize_var = "N", method = m, mse_type = "none")
    ref <- sae::eblupBHF(
      CornHec ~ CornPix + SoyBeansPix,
      dom = County, meanxpop = xpop[, c("County", "CornPix", "SoyBeansPix")],
      popnsize = xpop[, c("County", "N")], method = m, data = cornsoybean
    )
    expect_equal(ours$df_eblup$eblup, ref$eblup$eblup[match(ours$df_eblup$domain, ref$eblup$domain)],
      tolerance = 1e-6
    )
    expect_equal(ours$random_effect_var, ref$fit$refvar, tolerance = 1e-6)
    expect_equal(ours$residual_var, ref$fit$errorvar, tolerance = 1e-6)
    expect_equal(unname(ours$estcoef$beta), unname(ref$fit$fixed), tolerance = 1e-6)
  }
})

test_that("results do not depend on row order or on the type of domain codes", {
  base <- fit_corn(popsize_var = "N", mse_type = "none")
  sh <- corn_shuffled()
  shuf <- eblup_bhf(
    CornHec ~ CornPix + SoyBeansPix, sh$units, sh$xpop, "County", "N",
    mse_type = "none", print_result = FALSE
  )
  expect_equal(shuf$df_eblup$eblup[match(paste0("c", 1:12), shuf$df_eblup$domain)],
    base$df_eblup$eblup[match(1:12, base$df_eblup$domain)],
    tolerance = 1e-8
  )
  # output follows the row order of Xpop
  expect_equal(shuf$df_eblup$domain, sh$xpop$County)
})

test_that("unsampled domains get the synthetic estimator", {
  units <- cornsoybean[cornsoybean$County != 12, ]
  res <- eblup_bhf(
    CornHec ~ CornPix + SoyBeansPix, units, corn_xpop(), "County", "N",
    B = 20, seed = 1, print_result = FALSE
  )
  row12 <- res$df_eblup$domain == 12
  xpop <- corn_xpop()
  synth <- sum(c(1, xpop$CornPix[12], xpop$SoyBeansPix[12]) * res$estcoef$beta)
  expect_equal(res$df_eblup$eblup[row12], synth)
  expect_equal(res$df_eblup$samp_size[row12], 0)
  expect_true(is.finite(res$df_eblup$mse[row12]))
})

test_that("without popsize_var the target is the superpopulation mean", {
  res <- fit_corn(mse_type = "none")
  u <- res$df_eblup$random_effect
  xpop <- corn_xpop()
  synth <- cbind(1, xpop$CornPix, xpop$SoyBeansPix) %*% res$estcoef$beta
  expect_equal(res$df_eblup$eblup, as.numeric(synth) + u)
  expect_true(all(is.na(res$df_eblup$pop_size)))
})

test_that("bootstrap MSE is reproducible and does not depend on the threads", {
  a <- fit_corn(popsize_var = "N", B = 30, seed = 7)
  b <- fit_corn(popsize_var = "N", B = 30, seed = 7, n_threads = 2)
  expect_equal(a$df_eblup$mse, b$df_eblup$mse)
  expect_true(all(a$df_eblup$mse > 0))
  expect_equal(a$B, 30)
})

test_that("the seed does not change the session's random stream", {
  set.seed(1)
  x1 <- runif(1)
  set.seed(1)
  fit_corn(B = 5, seed = 3)
  x2 <- runif(1)
  expect_equal(x1, x2)
})

test_that("goodness of fit agrees with lme4-style full likelihood", {
  res <- fit_corn(method = "ML", mse_type = "none")
  expect_named(res$goodness, c("loglikelihood", "AIC", "BIC"))
  expect_equal(res$goodness[["AIC"]], -2 * res$goodness[["loglikelihood"]] + 2 * 5)
})

test_that("eblup_bhf() validates its arguments", {
  expect_error(fit_corn(method = "MLE"))
  expect_error(fit_corn(B = 0), "whole number")
  one <- cornsoybean[cornsoybean$County == 10, ]
  expect_error(
    eblup_bhf(CornHec ~ CornPix, one, corn_xpop(), "County", print_result = FALSE),
    "At least 2 sampled domains"
  )
})
