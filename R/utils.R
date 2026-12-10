#' Extract a column from a data frame given its name or a one-sided formula
#' @noRd
.get_variable <- function(data, variable, arg = "variable") {
  if (inherits(variable, "formula")) {
    variable <- all.vars(variable)
  }
  if (!is.character(variable) || length(variable) != 1) {
    cli::cli_abort("{.arg {arg}} must be a single column name or a one-sided formula such as {.code ~County}.")
  }
  if (!variable %in% colnames(data)) {
    cli::cli_abort("Column {.val {variable}} given in {.arg {arg}} is not found in the data.")
  }
  data[[variable]]
}

#' Prepare the unit-level data shared by hb_unit() and eblup_bhf()
#'
#' Units with a missing response are dropped (they carry no information about
#' the model). Domains are taken from `Xpop`, in its row order; sampled units are
#' matched to them by identifier, so neither data set has to be sorted and the
#' identifiers may be numeric or character.
#' @noRd
.prepare_unit <- function(formula, unit_data, Xpop, domain_var, popsize_var = NULL,
                          popnmean_xpop = NULL) {
  if (!inherits(formula, "formula") || length(formula) != 3) {
    cli::cli_abort("{.arg formula} must be a two-sided formula such as {.code y ~ x1 + x2}.")
  }
  if (!is.data.frame(unit_data)) cli::cli_abort("{.arg unit_data} must be a data frame.")
  if (!is.data.frame(Xpop)) cli::cli_abort("{.arg Xpop} must be a data frame.")

  # --- domains of the population, in the order of Xpop ---
  pop_dom <- .get_variable(Xpop, domain_var, "domain_var")
  if (anyNA(pop_dom)) cli::cli_abort("The domain identifier in {.arg Xpop} contains NA values.")
  dup <- unique(pop_dom[duplicated(pop_dom)])
  if (length(dup) > 0) {
    cli::cli_abort(c(
      "{.arg Xpop} must have one row per domain.",
      "x" = "Duplicated domain{?s}: {.val {utils::head(dup, 10)}}."
    ))
  }
  domains <- as.character(pop_dom)

  # --- sampled units ---
  mf <- stats::model.frame(formula, unit_data, na.action = stats::na.pass)
  tt <- stats::terms(mf)
  y_all <- stats::model.response(mf)
  if (!is.numeric(y_all)) cli::cli_abort("The response in {.arg formula} must be numeric.")
  dom_all <- .get_variable(unit_data, domain_var, "domain_var")
  keep <- !is.na(y_all)
  n_drop <- sum(!keep)
  if (sum(keep) == 0) cli::cli_abort("The response has no observed values.")
  mf <- mf[keep, , drop = FALSE]
  dom_unit <- dom_all[keep]
  if (anyNA(dom_unit)) {
    cli::cli_abort("The domain identifier in {.arg unit_data} contains NA values for sampled units.")
  }
  bad <- which(!stats::complete.cases(mf))
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "Auxiliary variables contain NA values for units with an observed response.",
      "x" = "Missing in {length(bad)} unit{?s}."
    ))
  }
  ys <- as.numeric(stats::model.response(mf))
  Xs <- stats::model.matrix(tt, mf)
  dom_idx <- match(as.character(dom_unit), domains)
  if (anyNA(dom_idx)) {
    miss <- unique(as.character(dom_unit[is.na(dom_idx)]))
    cli::cli_abort(c(
      "Every sampled domain must be a row of {.arg Xpop}.",
      "x" = "Not in {.arg Xpop}: {.val {utils::head(miss, 10)}}."
    ))
  }
  .check_design(Xs)

  # --- population means of the design columns ---
  if (is.null(popnmean_xpop)) {
    tt_x <- stats::delete.response(tt)
    mf_pop <- tryCatch(
      stats::model.frame(tt_x, Xpop, na.action = stats::na.pass, xlev = .xlevels(mf)),
      error = function(e) {
        cli::cli_abort(c(
          "Could not evaluate the right-hand side of {.arg formula} in {.arg Xpop}.",
          "i" = "Give the population means in {.arg Xpop} under the covariate names, or use {.arg popnmean_xpop}.",
          "x" = conditionMessage(e)
        ))
      }
    )
    Xbar <- stats::model.matrix(tt_x, mf_pop)
  } else {
    Xbar <- as.matrix(popnmean_xpop)
    if (nrow(Xbar) != length(domains)) {
      cli::cli_abort("{.arg popnmean_xpop} must have one row per row of {.arg Xpop} ({length(domains)}).")
    }
    if (ncol(Xbar) == ncol(Xs) - 1 && "(Intercept)" %in% colnames(Xs)) {
      Xbar <- cbind(`(Intercept)` = 1, Xbar)
    }
    colnames(Xbar) <- colnames(Xs)[seq_len(min(ncol(Xbar), ncol(Xs)))]
  }
  storage.mode(Xbar) <- "double"
  if (ncol(Xbar) != ncol(Xs)) {
    cli::cli_abort(
      "The population means have {ncol(Xbar)} column{?s}, but the design matrix has {ncol(Xs)}."
    )
  }
  bad <- !stats::complete.cases(Xbar)
  if (any(bad)) {
    cli::cli_abort(c(
      "The population means of the auxiliary variables in {.arg Xpop} contain NA values.",
      "x" = "Missing for {sum(bad)} domain{?s}: {.val {utils::head(domains[bad], 10)}}."
    ))
  }

  # --- sample and population sizes ---
  nd <- tabulate(dom_idx, nbins = length(domains))
  if (is.null(popsize_var)) {
    Nd <- rep(Inf, length(domains))
  } else {
    Nd <- as.numeric(.get_variable(Xpop, popsize_var, "popsize_var"))
    if (anyNA(Nd) || any(Nd <= 0)) {
      cli::cli_abort("The population sizes in {.arg popsize_var} must be positive and not NA.")
    }
    over <- which(nd > Nd)
    if (length(over) > 0) {
      cli::cli_abort(c(
        "The sample size exceeds the population size in {length(over)} domain{?s}.",
        "x" = "Domain{?s}: {.val {utils::head(domains[over], 10)}}."
      ))
    }
  }

  list(
    ys = ys, Xs = Xs, dom_idx = dom_idx, Xbar = Xbar, nd = nd, Nd = Nd,
    domains = domains, pop_dom = pop_dom, n_drop = n_drop
  )
}

#' Factor levels of a model frame, as stats:::.getXlevels()
#' @noRd
.xlevels <- function(mf) {
  tt <- stats::terms(mf)
  stats::.getXlevels(tt, mf)
}

#' Check the design matrix of the sampled units
#' @noRd
.check_design <- function(Xs) {
  n <- nrow(Xs)
  p <- ncol(Xs)
  if (p == 0) cli::cli_abort("The model has no regression coefficients.")
  if (n <= p) {
    cli::cli_abort(c(
      "Too few sampled units to fit the model: {n} for {p} regression coefficient{?s}.",
      "i" = "At least {p + 1} are needed."
    ))
  }
  qx <- qr(Xs)
  if (qx$rank < p) {
    alias <- colnames(Xs)[qx$pivot[seq.int(qx$rank + 1L, p)]]
    cli::cli_abort(c(
      "The auxiliary variables are linearly dependent in the sampled units (rank {qx$rank} of {p}).",
      "i" = "Remove or recombine {.val {alias}} (for example a constant covariate next to the intercept)."
    ))
  }
  invisible(TRUE)
}

#' Message about units dropped for a missing response
#' @noRd
.inform_dropped <- function(n_drop, quiet = FALSE) {
  if (n_drop > 0 && !quiet) {
    cli::cli_inform(c("i" = "{n_drop} unit{?s} with a missing response {?was/were} left out of the fit."))
  }
  invisible()
}

#' Evaluate code with a fixed seed, then restore the random number stream
#'
#' A NULL or negative seed leaves the stream as it is (no seed set).
#' @noRd
.with_seed <- function(seed, code) {
  if (is.null(seed) || seed < 0) {
    return(code)
  }
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  on.exit({
    if (is.null(old)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old, envir = globalenv())
    }
  })
  set.seed(seed)
  code
}
