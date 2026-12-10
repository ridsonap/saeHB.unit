
# saeHB.unit

<!-- badges: start -->

[![R-CMD-check](https://github.com/ridsonap/saeHB.unit/actions/workflows/check-standard.yaml/badge.svg)](https://github.com/ridsonap/saeHB.unit/actions/workflows/check-standard.yaml)
[![CRAN
status](https://www.r-pkg.org/badges/version/saeHB.unit)](https://CRAN.R-project.org/package=saeHB.unit)
[![CRAN
checks](https://badges.cranchecks.info/worst/saeHB.unit.svg)](https://cran.r-project.org/web/checks/check_results_saeHB.unit.html)
[![Monthly
downloads](https://cranlogs.r-pkg.org/badges/saeHB.unit)](https://CRAN.R-project.org/package=saeHB.unit)
[![Total
downloads](https://cranlogs.r-pkg.org/badges/grand-total/saeHB.unit)](https://CRAN.R-project.org/package=saeHB.unit)
<!-- badges: end -->

saeHB.unit estimates small area (domain) means from unit-level survey
data with the basic unit-level model of Battese, Harter and Fuller
(1988):

    y_dj = x_dj' beta + u_d + e_dj,   u_d ~ N(0, sigma_u^2),   e_dj ~ N(0, sigma_e^2)

where `y_dj` is the response of unit `j` in domain `d`, `x_dj` its
covariates and `u_d` the domain effect. The inputs are the sampled units
and, for every domain, the population means of the covariates, plus the
population size when the finite population mean is wanted.

| Function | Method | Uncertainty |
|----|----|----|
| `hb_unit()` | Hierarchical Bayes in Stan (via ‘cmdstanr’) with weakly informative priors (`bhf_prior()`) | Posterior SD and credible interval |
| `eblup_bhf()` | EBLUP with REML or ML in C++; reproduces `sae::eblupBHF()` | Parametric bootstrap MSE (Gonzalez-Manteiga et al., 2008) |

Both functions match units to domains by identifier, so row order does
not matter. They predict domains without sampled units from the model
and accept factors, interactions and transformations in the formula.

## Installation

``` r
install.packages("saeHB.unit")

# development version
# install.packages("remotes")
remotes::install_github("ridsonap/saeHB.unit")
```

`eblup_bhf()` runs without anything else. `hb_unit()` also needs
‘cmdstanr’ and CmdStan:

``` r
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

The Stan model is compiled once, on the first call of `hb_unit()`.

## Example: corn area in 12 Iowa counties

`Xpop` has one row per county: the county identifier, the population
means of the covariates under the names used in the formula, and the
population size.

``` r
library(saeHB.unit)

Xpop <- data.frame(
  County = cornsoybeanmeans$CountyIndex,
  CornPix = cornsoybeanmeans$MeanCornPixPerSeg,
  SoyBeansPix = cornsoybeanmeans$MeanSoyBeansPixPerSeg,
  N = cornsoybeanmeans$PopnSegments
)

m_hb <- hb_unit(
  formula = CornHec ~ CornPix + SoyBeansPix,
  unit_data = cornsoybean,
  Xpop = Xpop,
  domain_var = "County",
  popsize_var = "N",
  print_result = FALSE
)

m_eblup <- eblup_bhf(
  formula = CornHec ~ CornPix + SoyBeansPix,
  unit_data = cornsoybean,
  Xpop = Xpop,
  domain_var = "County",
  popsize_var = "N",
  B = 500,
  seed = 1,
  print_result = FALSE
)

data.frame(
  county = m_hb$df_hb$domain,
  n = m_hb$df_hb$samp_size,
  hb = m_hb$df_hb$hb,
  eblup = m_eblup$df_eblup$eblup,
  rse_hb = m_hb$df_hb$rse,
  rse_eblup = m_eblup$df_eblup$rse
) |>
  round(2)
#>    county n     hb  eblup rse_hb rse_eblup
#> 1       1 1 122.97 122.58   7.36      6.74
#> 2       2 1 123.82 123.53   6.88      7.18
#> 3       3 1 112.08 113.03   8.81      7.81
#> 4       4 2 114.87 114.99   7.04      7.17
#> 5       5 3 136.92 137.27   6.19      5.22
#> 6       6 3 108.90 108.98   6.78      6.71
#> 7       7 3 116.50 116.48   6.09      6.35
#> 8       8 3 122.63 122.77   5.56      6.22
#> 9       9 4 111.22 111.56   6.25      5.77
#> 10     10 5 124.39 124.16   4.97      5.10
#> 11     11 5 113.15 112.46   6.38      5.81
#> 12     12 6 131.23 131.25   4.30      4.90
```

Posterior summary of the coefficients, and whether the chains converged
(largest R-hat below 1.01 and no divergent transitions):

``` r
round(m_hb$estcoef[, c("mean", "sd", "ci_lower", "ci_upper", "rhat")], 3)
#>               mean     sd ci_lower ci_upper  rhat
#> (Intercept) 17.884 32.461  -47.221   81.529 1.003
#> CornPix      0.366  0.069    0.230    0.504 1.002
#> SoyBeansPix -0.029  0.070   -0.168    0.107 1.002
m_hb$convergence
#> [1] TRUE
```

## Domains without sample

Units with a missing response are left out, and domains without sampled
units are predicted from the model. In `dummy_unit`, five of the 30
domains have no observed response; `dummy_area` holds the true domain
means (`parameter`).

``` r
m_dummy <- hb_unit(
  formula = y_di ~ x1 + x2,
  unit_data = dummy_unit,
  Xpop = dummy_area,
  domain_var = "domain",
  print_result = FALSE
)

df_cmp <- data.frame(
  n = m_dummy$df_hb$samp_size,
  hb = m_dummy$df_hb$hb,
  true = dummy_area$parameter
)
head(df_cmp[order(df_cmp$n), ], 7)
#>     n       hb     true
#> 14  0 76.26889 75.81387
#> 16  0 76.26070 74.04661
#> 22  0 76.08591 75.33574
#> 27  0 76.33592 76.30384
#> 29  0 76.43450 74.98062
#> 3  26 73.61443 73.35885
#> 6  26 76.95845 77.30116
```

## References

- Battese, G. E., Harter, R. M., & Fuller, W. A. (1988). An
  error-components model for prediction of county crop areas using
  survey and satellite data. *Journal of the American Statistical
  Association*, 83(401), 28-36. <doi:10.1080/01621459.1988.10478561>
- Carpenter, B., et al. (2017). Stan: A probabilistic programming
  language. *Journal of Statistical Software*, 76(1), 1-32.
  <doi:10.18637/jss.v076.i01>
- Gonzalez-Manteiga, W., Lombardia, M. J., Molina, I., Morales, D., &
  Santamaria, L. (2008). Bootstrap mean squared error of a small-area
  EBLUP. *Journal of Statistical Computation and Simulation*, 78(5),
  443-462. <doi:10.1080/00949650601141811>
- Rao, J. N. K., & Molina, I. (2015). *Small Area Estimation* (2nd ed.).
  Wiley.
