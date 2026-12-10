## R CMD check results

0 errors | 0 warnings | 1 note

Local check: macOS arm64, R 4.6.1, `R CMD check --as-cran` with the CRAN
incoming checks.

* The note is from the local environment: HTML Tidy is too old to validate the
  HTML manual.
* 'cmdstanr' is in Suggests and comes from the Additional_repositories
  <https://stan-dev.r-universe.dev> (the incoming check lists it as available
  there). Examples and tests that need 'cmdstanr' or CmdStan run only when both
  are installed, so the package installs and checks cleanly without them.

## Update

This updates 0.1.0:

* the hierarchical Bayes model moves from 'rjags' to Stan through 'cmdstanr',
  with corrected methodology;
* an EBLUP fitted in C++ is added.

See NEWS.md.
