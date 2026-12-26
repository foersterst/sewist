#' Summarise the log marginal likelihoods of BayesTraits chains
#'
#' @description
#' `summarise_stones()` reads the `Stones` files of one or more MCMC chains.
#' These files contain the results of the stepping-stone sampler. The function
#' gets the log marginal likelihood of each chain from the last line of each
#' file.
#'
#' @param stones A character vector with the paths of the `Stones` files, one
#'   for each chain. For example, the `path` column of the rows of
#'   [fit_fabric()] where `file` is `"Stones"`.
#' @param print `TRUE` or `FALSE`. If `TRUE`, the function shows a summary in
#'   the console: the mean, the standard error of the mean, the standard
#'   deviation, the minimum, the maximum and the range of the log marginal
#'   likelihoods, and the chain that is most different from the mean.
#'
#' @details
#' Use the log marginal likelihoods to compare models with Bayes factors. The
#' log marginal likelihoods of the chains of one model must be similar. If one
#' chain is very different from the other chains, run more chains or make the
#' chains longer.
#'
#' With the `RJLockModel` command, which [fit_fabric()] writes when
#' `lock_model = TRUE`, each chain calculates its log marginal likelihood for
#' the model that it had at its last iteration. The chains thus give different
#' values. The standard error of the mean, `sd / sqrt(n)`, shows how precise
#' the mean of the chains is. Compare it with the difference between the
#' models: the difference must be much larger than the standard error. More
#' chains make the standard error smaller, but they do not remove an error
#' that comes from chains that did not converge.
#'
#' @return A tibble with one row for each chain, invisibly. The tibble has the
#'   columns `chain` and `lml` (the log marginal likelihood). The attribute
#'   `se` holds the standard error of the mean of `lml`. It is `NA` if there
#'   is only one chain. Get it with `attr(x, "se")`.
#'
#' @seealso [fit_fabric()] to run the stepping-stone sampler with the
#'   argument `stones`.
#'
#' @export
#' @examples
#' \dontrun{
#' fit <- fit_fabric(tree, dd,
#'   priors = list(beta = "gamma 4.08 0.0703"),
#'   n_chains = 4, iterations = 1e6, burnin = 1e5, sample = 1000,
#'   stones = c(100, 1000)
#' )
#' lml <- summarise_stones(fit$path[fit$file == "Stones"])
#' }
summarise_stones <- function(stones, print = TRUE) {
  .check_files(stones)
  .check_flag(print)
  n <- length(stones)
  lml <- numeric(n)
  cli::cli_progress_bar("Reading stones files", total = n)
  for (i in seq_len(n)) {
    lml[[i]] <- .read_lml(stones[[i]])
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  result <- tibble::new_tibble(
    tibble::tibble(chain = seq_len(n), lml = lml),
    se = stats::sd(lml) / sqrt(n),
    class = "sewist_stones"
  )
  if (print) {
    print(result)
  }
  invisible(result)
}

# Internals --------------------------------------------------------------

#' Read the log marginal likelihood of a Stones file
#'
#' @param stones_file A string. The path of the `Stones` file.
#' @param call The environment of the function that the error message shows.
#' @return A number. The log marginal likelihood.
#' @noRd
.read_lml <- function(stones_file, call = rlang::caller_env()) {
  lines <- readLines(stones_file)
  lml <- lines[stringr::str_detect(lines, "^Log marginal likelihood:")]
  if (length(lml) == 0) {
    cli::cli_abort(
      c(
        "Can't find the log marginal likelihood in {.file {stones_file}}.",
        "i" = "Make sure that the chain finished."
      ),
      call = call
    )
  }
  as.numeric(stringr::str_remove(lml[[length(lml)]], "^.*\t"))
}
