# saeHB.unit 0.2.0

## Breaking changes and methodological fixes

* `hb_unit()` now fits the model with Stan through 'cmdstanr' (in Suggests;
  CmdStan must be installed) instead of JAGS, with 4 chains, split R-hat, ESS
  and divergence diagnostics (`convergence`, `diagnostics`).
* The iterative prior updating of 0.1.0 (`iter.update`) was removed. It re-ran
  the sampler with the posterior of one run as the prior of the next, which uses
  the data several times and understates the posterior uncertainty. `iter.update`,
  `coef`, `var.coef` and `tau.u` are deprecated and ignored.
* The default priors were `Gamma(1, 1)` on the precisions and `N(0, 1)` on the
  coefficients. They depend on the units of the data and contradicted it (on
  `cornsoybean`, `sigma2_e` is about 300). The new defaults (`bhf_prior()`) are
  weakly informative and scaled to the data: half-normal priors with scale
  `sd(y)` on `sigma_u` and `sigma_e`, and normal priors with SD
  `10 * sd(y) / sd(x)` on the slopes.
* Results now exclude the warmup draws; 0.1.0 summarised all draws, burn-in
  included.
* Units are matched to domains by identifier. 0.1.0 used the raw domain code as
  an index and, with missing responses, assumed unit rows sorted by domain in
  the order of the area data, so units could be attached to the wrong domain.
* Only units with a missing response are left out; 0.1.0 dropped units with a
  missing value in any column.
* Factors, interactions and transformations in `formula` are handled through the
  design matrix (coefficient names from `model.matrix()`), and intercept-only
  models work.
* New `popsize_var` gives the finite population mean of each domain (Battese et
  al. 1988), including the non-sampled units; without it the superpopulation
  mean `Xbar' beta + u` is estimated as before.
* Arguments follow 'fastsae': `unit_data`, `Xpop`, `domain_var`. `data_unit`,
  `data_area` and `domain` are deprecated aliases. `iter.mcmc` and `burn.in` are
  deprecated in favour of `iter_sampling` and `iter_warmup`. `plot` now defaults
  to `FALSE`.
* The output has `df_hb`, `estcoef`, `hyperpar`, `random_effect_var`,
  `residual_var`, `draws` and `fit`; `Est`, `coefficient` and `refVar` keep the
  layout of 0.1.0. `result_mcmc` was removed; use `draws`.

## New features

* New `eblup_bhf()`: EBLUP of the Battese-Harter-Fuller model fitted by REML or
  ML in C++ (RcppArmadillo), with the parametric bootstrap MSE of
  Gonzalez-Manteiga et al. (2008) run in parallel with OpenMP. It reproduces
  `sae::eblupBHF()`. The code is adapted from 'fastsae'.
* New `bhf_prior()` to set the priors of `hb_unit()`.
* 'rjags', 'coda' and 'dplyr' are no longer dependencies.

## Documentation

* New title and description, README with a short overview of the package, and
  examples for all exported functions and methods.

# saeHB.unit 0.1.0

* Added a `NEWS.md` file to track changes to the package.
