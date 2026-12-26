#' Show the priors
#'
#' @description
#' This method shows the result of [tune_priors()] in two sections. The beta
#' prior section shows a table with the log-likelihood, the mode, the
#' threshold and the prior string of each distribution. The best distribution
#' is in green. The trend prior section shows the trend prior and how the
#' function calculated it. At the end, the method shows the code for the
#' priors in [fit_fabric()].
#'
#' @param x The result of [tune_priors()].
#' @param ... Not used.
#'
#' @return `x`, invisibly.
#'
#' @export
print.sewist_priors <- function(x, ...) {
  fits <- x$fits
  trend <- x$trend
  n <- nrow(x$branches)
  sigma2 <- .format_number(x$bm$sigma2)
  cli::cli_alert_success("Priors from {n} branches (sigma^2 = {sigma2})")

  distribution <- format(c("Distribution", fits$distribution))
  body <- seq_len(nrow(fits)) + 1
  distribution[body][fits$best] <- cli::col_green(distribution[body][fits$best])
  threshold <- ifelse(is.na(fits$threshold), "none", .format_number(fits$threshold))
  columns <- list(
    distribution,
    .format_cells("Log-lik", formatC(fits$loglik, format = "f", digits = 2)),
    .format_cells("Mode", .format_number(fits$mode)),
    .format_cells("Threshold", threshold),
    format(c("Prior", fits$prior))
  )
  cost <- attr(x, "cost")
  .print_table(
    "Beta prior",
    columns,
    c(
      paste0(cli::col_green("Green"), ": best prior (the highest log-likelihood)."),
      cli::format_inline(
        "Threshold: for a cost of {cost} at the highest point of each prior ({.code beta_cost = {cost}} in {.fn fit_fabric})."
      )
    )
  )

  height <- .format_number(trend$tree_height)
  cli::cli_verbatim(c(
    " ",
    cli::rule(left = "Trend prior"),
    cli::format_inline("Prior: {.val {trend$prior}}"),
    cli::format_inline(
      "sd = {trend$scale} * sqrt(sigma^2 / T), with T = {height} (the root-to-tip distance)."
    ),
    " ",
    cli::format_inline(
      "Use: {.code priors = list(beta = \"{x$priors$beta}\", trend = \"{x$priors$trend}\")}"
    )
  ))
  invisible(x)
}

#' Show the summary of the log marginal likelihoods
#'
#' @description
#' This method shows a summary of the result of [summarise_stones()]: the log
#' marginal likelihood of each chain, the mean, the standard error of the
#' mean, the standard deviation, the minimum, the maximum and the range. It
#' also shows the chain that is most different from the mean.
#'
#' If the tibble does not have the columns `chain` and `lml`, the method shows
#' the tibble as usual.
#'
#' @param x The result of [summarise_stones()].
#' @param ... Not used.
#'
#' @return `x`, invisibly.
#'
#' @export
print.sewist_stones <- function(x, ...) {
  if (!all(c("chain", "lml") %in% names(x)) || nrow(x) == 0) {
    return(NextMethod())
  }
  lml <- x$lml
  n <- length(lml)
  m <- mean(lml)
  fmt <- \(v) formatC(v, format = "f", digits = 3)
  values <- paste0(x$chain, ": ", fmt(lml))
  cli::cli_rule(left = "Log marginal likelihood of {n} chain{?s}")
  bullets <- c(
    "*" = "Chains: {values}",
    "*" = "Mean: {fmt(m)}",
    "*" = "SE of the mean: {fmt(attr(x, \"se\"))}",
    "*" = "SD: {fmt(stats::sd(lml))}",
    "*" = "Min: {fmt(min(lml))} (chain {x$chain[which.min(lml)]})",
    "*" = "Max: {fmt(max(lml))} (chain {x$chain[which.max(lml)]})",
    "*" = "Range: {fmt(max(lml) - min(lml))}"
  )
  if (n > 1) {
    far <- which.max(abs(lml - m))
    side <- if (lml[[far]] > m) "above" else "below"
    bullets <- c(
      bullets,
      "i" = "Chain {x$chain[far]} is the most different from the mean: {fmt(abs(lml[far] - m))} log units {side} the mean."
    )
  }
  cli::cli_bullets(bullets)
  invisible(x)
}

#' Show the summary of the parameters
#'
#' @description
#' This method shows the pooled results of [summarise_log()] as a table: for
#' each parameter, the mean, the median, the standard deviation, the standard
#' deviation of the chain means (SD chains), the median absolute deviation,
#' the credible interval, the two effective sample sizes and R-hat. The
#' statistics have 4 significant digits. The method shows in yellow the
#' values that do not agree with the recommendations of Vehtari et al. (2021):
#' an effective sample size below 400, or an R-hat of more than 1.01.
#'
#' @param x The result of [summarise_log()].
#' @param ... Not used.
#'
#' @return `x`, invisibly.
#'
#' @export
print.sewist_summary <- function(x, ...) {
  pooled <- x$pooled
  n_chains <- attr(x, "n_chains")
  n_samples <- attr(x, "n_samples")
  percent <- format(attr(x, "prob") * 100)
  each <- if (n_chains > 1) " each" else ""
  after <- if (attr(x, "burnin") > 0) " after burn-in" else ""
  header <- cli::format_inline(
    "Summary of {n_chains} chain{?s} (pooled, {n_samples} samples{each}{after}, {percent}% CI)"
  )
  bulk <- .format_cells("ESS bulk", formatC(pooled$ess_bulk, format = "f", digits = 0))
  tail <- .format_cells("ESS tail", formatC(pooled$ess_tail, format = "f", digits = 0))
  rhat <- .format_cells("R-hat", formatC(pooled$rhat, format = "f", digits = 3))
  body <- seq_along(pooled$parameter) + 1
  bulk[body] <- .paint(bulk[body], .low_ess(pooled$ess_bulk))
  tail[body] <- .paint(tail[body], .low_ess(pooled$ess_tail))
  rhat[body] <- .paint(rhat[body], .high_rhat(pooled$rhat))
  legend <- paste0(
    cli::col_yellow("Yellow"),
    ": ESS below 400, or R-hat above 1.01 (Vehtari et al. 2021)."
  )
  .print_table(
    header,
    list(
      format(c("Parameter", pooled$parameter)),
      .format_cells("Mean", .format_number(pooled$mean)),
      .format_cells("Median", .format_number(pooled$median)),
      .format_cells("SD", .format_number(pooled$sd)),
      .format_cells("SD chains", .format_number(pooled$sd_chains)),
      .format_cells("MAD", .format_number(pooled$mad)),
      .format_cells("Lower", .format_number(pooled$lower)),
      .format_cells("Upper", .format_number(pooled$upper)),
      bulk,
      tail,
      rhat
    ),
    legend
  )
  invisible(x)
}

# Internals --------------------------------------------------------------

#' Find the R-hat values that are too high
#'
#' The threshold of 1.01 comes from Vehtari et al. (2021).
#'
#' @param x A numeric vector of R-hat values.
#' @return A logical vector. `TRUE` where the value is more than 1.01.
#' @noRd
.high_rhat <- function(x) {
  !is.na(x) & x > 1.01
}

#' Find the effective sample sizes that are too small
#'
#' The threshold of 400 comes from Vehtari et al. (2021).
#'
#' @param x A numeric vector of effective sample sizes.
#' @return A logical vector. `TRUE` where the value is less than 400.
#' @noRd
.low_ess <- function(x) {
  !is.na(x) & x < 400
}

#' Colour table cells yellow
#'
#' @param text A character vector. The aligned cells.
#' @param flag A logical vector. `TRUE` for the cells to colour.
#' @return A character vector with ANSI colours where `flag` is `TRUE`.
#' @noRd
.paint <- function(text, flag) {
  text[flag] <- cli::col_yellow(text[flag])
  text
}
