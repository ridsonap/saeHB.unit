#' Check that cmdstanr and CmdStan are available
#' @noRd
.check_cmdstan <- function() {
  if (!requireNamespace("cmdstanr", quietly = TRUE)) {
    cli::cli_abort(c(
      "{.fn hb_unit} needs the {.pkg cmdstanr} package.",
      "i" = "Install it with {.code install.packages(\"cmdstanr\", repos = c(\"https://stan-dev.r-universe.dev\", getOption(\"repos\")))}",
      "i" = "then install CmdStan with {.code cmdstanr::install_cmdstan()}."
    ))
  }
  ver <- tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL)
  if (is.null(ver)) {
    cli::cli_abort(c(
      "CmdStan is not installed or its path is not set.",
      "i" = "Install it with {.code cmdstanr::install_cmdstan()} or set it with {.fn cmdstanr::set_cmdstan_path}."
    ))
  }
  invisible(TRUE)
}

#' Is the HB engine usable? (cmdstanr and CmdStan both present)
#' @noRd
.cmdstan_available <- function() {
  requireNamespace("cmdstanr", quietly = TRUE) &&
    !is.null(tryCatch(cmdstanr::cmdstan_version(error_on_NA = FALSE), error = function(e) NULL))
}

#' Compile (once) and return the Stan model of the BHF model
#'
#' The Stan program shipped in inst/stan is copied to the user cache directory
#' and compiled there, since the installed package directory may be read-only.
#' cmdstanr recompiles only when the program or CmdStan has changed.
#' @noRd
.bhf_stan_model <- function(quiet = TRUE) {
  src <- system.file("stan", "bhf.stan", package = "saeHB.unit", mustWork = TRUE)
  cache <- file.path(tools::R_user_dir("saeHB.unit", which = "cache"), "stan")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  dest <- file.path(cache, "bhf.stan")
  if (!file.exists(dest) || !identical(readLines(src), readLines(dest))) {
    file.copy(src, dest, overwrite = TRUE)
  }
  compile <- function() cmdstanr::cmdstan_model(dest, dir = cache, quiet = quiet)
  if (quiet) suppressMessages(compile()) else compile()
}
