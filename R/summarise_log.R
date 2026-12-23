#' Summarise and check BayesTraits chains
#'
#' @description
#' `summarise_log()` reads the `Log` files of one or more MCMC chains. For
#' each parameter, it calculates summary statistics (the mean, the median, the
#' standard deviation, the median absolute deviation and a credible interval)
#' and the convergence diagnostics of the posterior package (the Monte Carlo
#' standard errors, the bulk and tail effective sample sizes and R-hat). It
#' does this for each chain and for all the chains together (pooled).
#'
#' @param logfile A character vector with the paths of the `Log` files, one
#'   for each chain. For example, the `path` column of the rows of
#'   [fit_fabric()] where `file` is `"Log"`.
#' @param burnin A number from 0 to less than 1. The proportion of the
#'   samples to remove from the start of each chain.
#' @param prob A number between 0 and 1. The probability of the credible
#'   interval.
#' @param print `TRUE` or `FALSE`. If `TRUE`, the function shows the pooled
#'   results in the console.
#'
#' @details
#' The function uses only the parameters that change during the chains. It
#' does not use `Iteration` and `Tree No`. If the chains have different
#' numbers of samples, the function uses the first samples of each chain, up
#' to the number of samples of the shortest chain.
#'
#' `burnin` removes the first `burnin` proportion of the samples of each
#' chain, before all the other steps. The default of 0 removes nothing,
#' because BayesTraits usually removes the burn-in before it writes the `Log`
#' file. Use `burnin` only if the chains need more burn-in than the `burnin`
#' argument of [fit_fabric()] gave them.
#'
#' The credible interval goes from the `(1 - prob) / 2` quantile to the
#' `1 - (1 - prob) / 2` quantile, with [posterior::quantile2()].
#'
#' The diagnostics come from the posterior package:
#'
#' * `ess_bulk` and `ess_tail` are the effective sample sizes of
#'   [posterior::ess_bulk()] and [posterior::ess_tail()]. `ess_bulk` shows how
#'   good the samples are for the centre of the posterior distribution, and
#'   `ess_tail` shows how good they are for the tails, and thus for the
#'   interval.
#' * The `mcse_` columns are the Monte Carlo standard errors of
#'   [posterior::mcse_mean()], [posterior::mcse_median()] and
#'   [posterior::mcse_quantile()]. They are in the units of the parameter. A
#'   Monte Carlo standard error shows how much of the value comes from the
#'   length of the chains, and not from the data. Thus, it tells you how many
#'   digits of the value you can report, and if the ends of the interval are
#'   stable. Do not use these values if R-hat or the effective sample sizes
#'   show a problem, because then they are too small.
#' * `rhat` is the rank-normalized split R-hat of [posterior::rhat()]. For one
#'   chain, it compares the first half and the second half of that chain. For
#'   the pooled chains, it also compares the chains.
#'
#' The pooled results use all the samples of all the chains together. Thus,
#' the pooled `sd` includes the variation within the chains and the variation
#' between the chains. The pooled `sd_chains` shows only the variation between
#' the chains. If the chains converged, `sd_chains` is small in relation to
#' `sd`.
#'
#' In the console, the function shows in yellow the values that do not agree
#' with the recommendations of Vehtari et al. (2021): an effective sample size
#' below 400, or an R-hat of more than 1.01.
#'
#' @references
#' Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., and Burkner, P.-C.
#' (2021). Rank-normalization, folding, and localization: an improved R-hat
#' for assessing convergence of MCMC (with discussion). *Bayesian Analysis*
#' 16(2), 667-718. \doi{10.1214/20-BA1221}
#'
#' @return A list with two tibbles, invisibly:
#'   * `per_chain`: One row for each parameter of each chain, with the columns
#'     `chain`, `parameter`, `mean`, `mcse_mean`, `median`, `mcse_median`,
#'     `sd`, `mad`, `lower`, `mcse_lower`, `upper`, `mcse_upper`, `ess_bulk`,
#'     `ess_tail` and `rhat`.
#'   * `pooled`: The same columns, without `chain` and with `sd_chains` after
#'     `sd`. `sd_chains` is the standard deviation of the means of the chains.
#'     It is `NA` if there is only one chain.
#'
#' @seealso [fit_fabric()] to make the `Log` files, and [summarise_stones()]
#'   for the log marginal likelihoods.
#'
#' @export
#' @examples
#' \dontrun{
#' fit <- fit_fabric(tree, dd,
#'   priors = list(beta = "gamma 4.08 0.0703"),
#'   n_chains = 4, iterations = 1e6, burnin = 1e5, sample = 1000
#' )
#' summary <- summarise_log(fit$path[fit$file == "Log"])
#' summary$per_chain
#' }
summarise_log <- function(logfile, burnin = 0, prob = 0.95, print = TRUE) {
  .check_files(logfile)
  if (!is.numeric(burnin) || length(burnin) != 1 || is.na(burnin) || burnin < 0 || burnin >= 1) {
    cli::cli_abort("{.arg burnin} must be one number from 0 to less than 1.")
  }
  if (!is.numeric(prob) || length(prob) != 1 || is.na(prob) || prob <= 0 || prob >= 1) {
    cli::cli_abort("{.arg prob} must be one number between 0 and 1.")
  }
  .check_flag(print)
  samples <- .read_logs(logfile)
  samples <- .drop_burnin(samples, burnin)
  n <- length(samples)
  params <- .varying_params(samples, logfile)
  n_rows <- purrr::map_int(samples, nrow)
  n_keep <- min(n_rows)
  if (any(n_rows != n_keep)) {
    cli::cli_inform(c(
      "i" = "The chains have different numbers of samples. The function uses the first {n_keep} samples of each chain."
    ))
  }
  draws <- .as_draws(samples, params, n_keep)
  per_chain <- vector("list", n)
  cli::cli_progress_bar("Summarising chains", total = n + 1)
  for (i in seq_len(n)) {
    stats <- .summary_stats(posterior::subset_draws(draws, chain = i), prob)
    per_chain[[i]] <- tibble::add_column(stats, chain = i, .before = 1)
    cli::cli_progress_update()
  }
  pooled <- .summary_stats(draws, prob)
  per_chain <- purrr::list_rbind(per_chain)
  sd_chains <- purrr::map_dbl(pooled$parameter, \(p) {
    stats::sd(per_chain$mean[per_chain$parameter == p])
  })
  pooled <- tibble::add_column(pooled, sd_chains = sd_chains, .after = "sd")
  cli::cli_progress_done()
  result <- structure(
    list(per_chain = per_chain, pooled = pooled),
    class = "sewist_summary",
    n_chains = n,
    n_samples = n_keep,
    burnin = burnin,
    prob = prob
  )
  if (print) {
    print(result)
  }
  invisible(result)
}

# Internals --------------------------------------------------------------

#' Put the samples of the chains in a draws array
#'
#' @param samples A list of data frames, one for each chain.
#' @param params A character vector. The parameters to use.
#' @param n_keep A whole number. The number of samples to use from each chain.
#' @return A [posterior::draws_array] with the dimensions iteration, chain and
#'   variable.
#' @noRd
.as_draws <- function(samples, params, n_keep) {
  values <- array(
    NA_real_,
    dim = c(n_keep, length(samples), length(params)),
    dimnames = list(NULL, NULL, params)
  )
  for (i in seq_along(samples)) {
    values[, i, ] <- as.matrix(samples[[i]][seq_len(n_keep), params, drop = FALSE])
  }
  posterior::as_draws_array(values)
}

#' Remove the burn-in samples of each chain
#'
#' @param samples A list of data frames, one for each chain.
#' @param burnin A number from 0 to less than 1. The proportion of the samples
#'   to remove from the start of each chain.
#' @param call The environment of the function that the error message shows.
#' @return The list of data frames, without the first `burnin` proportion of
#'   the rows of each data frame.
#' @noRd
.drop_burnin <- function(samples, burnin, call = rlang::caller_env()) {
  if (burnin == 0) {
    return(samples)
  }
  n_drop <- purrr::map_int(samples, \(x) as.integer(floor(nrow(x) * burnin)))
  samples <- purrr::map2(samples, n_drop, \(x, k) {
    x[seq.int(k + 1, nrow(x)), , drop = FALSE]
  })
  n_left <- purrr::map_int(samples, nrow)
  if (any(n_left < 4)) {
    cli::cli_abort(
      c(
        "A {.arg burnin} of {burnin} leaves too few samples: {min(n_left)} in the shortest chain.",
        "i" = "Use a smaller {.arg burnin}."
      ),
      call = call
    )
  }
  percent <- format(burnin * 100)
  cli::cli_inform(c(
    "i" = "Removed the first {percent}% of the samples of each chain as burn-in."
  ))
  samples
}

#' Calculate the summary statistics and the diagnostics of a draws array
#'
#' @param draws A [posterior::draws_array].
#' @param prob A number. The probability of the credible interval.
#' @return A tibble with the columns `parameter`, `mean`, `median`, `sd`,
#'   `mad`, `lower`, `upper`, `ess_bulk`, `ess_tail` and `rhat`.
#' @noRd
.summary_stats <- function(draws, prob) {
  alpha <- (1 - prob) / 2
  stats <- posterior::summarise_draws(
    draws,
    "mean",
    mcse_mean = \(x) unname(posterior::mcse_mean(x)),
    "median",
    mcse_median = \(x) unname(posterior::mcse_median(x)),
    "sd",
    "mad",
    lower = \(x) unname(posterior::quantile2(x, probs = alpha)),
    mcse_lower = \(x) unname(posterior::mcse_quantile(x, probs = alpha)),
    upper = \(x) unname(posterior::quantile2(x, probs = 1 - alpha)),
    mcse_upper = \(x) unname(posterior::mcse_quantile(x, probs = 1 - alpha)),
    "ess_bulk",
    "ess_tail",
    "rhat"
  )
  stats <- tibble::as_tibble(stats)
  names(stats)[[1]] <- "parameter"
  stats
}
