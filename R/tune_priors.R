#' Find priors for the Fabric betas and the global trend
#'
#' @description
#' `tune_priors()` finds a prior for the betas and a prior for the global
#' trend of the Fabric model. It fits Brownian motion by maximum likelihood
#' with [geiger::fitContinuous()] to get the rate, sigma^2. Then it scales both
#' priors to what Brownian motion would do on the tree.
#'
#' For the betas, the function uses the method of `FabricUniversalPrior.py`
#' from FabricTools:
#'
#' 1. For each branch, calculate the expected change under Brownian motion,
#'    `2 * sqrt(3 * sigma^2 * t)`. `t` is the length of the branch.
#' 2. Fit a gamma, a Weibull and a lognormal distribution to these changes by
#'    maximum likelihood.
#' 3. Select the distribution with the highest log-likelihood.
#'
#' For the trend, the function uses a normal prior with a mean of 0 and a
#' standard deviation of `trend_scale * sqrt(sigma^2 / T)`. `T` is the mean
#' distance from the root to the tips.
#'
#' Give the result to [fit_fabric()] in `priors = result$priors`.
#'
#' @param tree A rooted, fully bifurcating `ape::phylo` tree. All branch
#'   lengths must be more than 0.
#' @param data A data frame. The first column contains the species names. These
#'   names must be the same as the tip labels of `tree`. The second column
#'   contains the trait.
#' @param sigma2 `NULL`, or a positive number. If `NULL`, the function
#'   calculates sigma^2 with [geiger::fitContinuous()]. Otherwise, the function
#'   uses this value.
#' @param cost A number. The cost, in log units, of one beta at the highest
#'   point of the beta prior. The function uses it only to show the threshold
#'   of each beta prior. Give the same value to `beta_cost` in [fit_fabric()].
#' @param trend_scale A positive number. The function multiplies the standard
#'   deviation of the trend prior by this number. Use a value more than 1 for
#'   a wider prior.
#' @param print `TRUE` or `FALSE`. If `TRUE`, the function shows the priors in
#'   the console.
#'
#' @details
#' # Beta prior
#'
#' The threshold is `-cost - log(max density)`. [fit_fabric()] calculates it
#' in the same way from `beta_cost`. It makes the cost of a beta exactly
#' `cost` at the most probable value of the prior, and more for all the other
#' values. The threshold is thus different for each distribution. A gamma or
#' Weibull prior with a shape below 1 has no highest point, so it has no
#' threshold. You can't use such a prior with [fit_fabric()]. If the best
#' prior has this problem, the function tells you the best prior that you can
#' use.
#'
#' The `Fabric` command of BayesTraits uses a flat threshold of -2 in place of
#' this calculation. The cost of a beta is then `2 - log(max density)`, which
#' is usually not 2.
#'
#' The parameters in the prior strings are in the order that BayesTraits
#' expects: gamma shape and scale; Weibull scale and shape; lognormal mean and
#' standard deviation of the log values.
#'
#' # Trend prior
#'
#' Pagel et al. (2022) used a normal prior with a standard deviation of 0.1,
#' and BayesTraits uses a standard deviation of 1. These values do not change
#' with the units of the trait or the tree. The trend prior of `tune_priors()`
#' does change with them. It is a method of sewist, not of Pagel et al.
#'
#' The trend is a change of the trait mean for each unit of time. Over the
#' depth of the tree, `T`, a trend of `sqrt(sigma^2 / T)` moves the mean as
#' much as the typical random change under Brownian motion,
#' `sqrt(sigma^2 * T)`. With `trend_scale = 1`, 95% of the prior is between
#' trends that move the mean by 2 times this random change in each direction.
#'
#' If the tree is not ultrametric and the data have a real trend, the
#' Brownian motion fit includes part of the trend in sigma^2. Then the prior
#' is a little wider.
#'
#' @return A list, invisibly, with these elements:
#'   * `priors`: A list with the prior strings `beta` (the best distribution)
#'     and `trend`. Give it to [fit_fabric()].
#'   * `threshold`: The threshold of the best beta prior, or `NA`.
#'   * `fits`: A tibble with one row for each beta distribution and the
#'     columns `distribution`, `loglik`, `best`, `shape`, `scale`, `meanlog`,
#'     `sdlog`, `mode`, `prior` and `threshold`.
#'   * `trend`: A tibble with the columns `sigma2`, `tree_height` (`T`),
#'     `scale` (`trend_scale`), `sd` and `prior`.
#'   * `bm`: A tibble with the Brownian motion fit: `sigma2`, `root` and
#'     `loglik`. `root` and `loglik` are `NA` if you gave `sigma2`.
#'   * `branches`: A tibble with one row for each branch and the columns
#'     `parent`, `child`, `branch_length` and `beta` (the expected change).
#'   * `densities`: A tibble with the density of each beta distribution on a
#'     grid of values, for plots. The columns are `distribution`, `x` and
#'     `density`.
#'
#' @references Pagel, M., O'Donovan, C., & Meade, A. (2022). General
#'   statistical model shows that macroevolutionary patterns and processes are
#'   consistent with Darwinian gradualism. *Nature Communications*, 13, 1113.
#'
#' @seealso [fit_fabric()] to fit the model with the priors.
#'
#' @export
#' @examples
#' \dontrun{
#' tp <- tune_priors(diplocentrus$tree, diplocentrus$data)
#' tp$fits
#'
#' fit <- fit_fabric(
#'   diplocentrus$tree,
#'   diplocentrus$data,
#'   priors = tp$priors,
#'   iterations = 1e6,
#'   burnin = 1e5,
#'   sample = 1000
#' )
#' }
tune_priors <- function(
  tree,
  data,
  sigma2 = NULL,
  cost = 2,
  trend_scale = 1,
  print = TRUE
) {
  if (!is.numeric(cost) || length(cost) != 1 || is.na(cost) || cost < 0) {
    cli::cli_abort("{.arg cost} must be one number of 0 or more.")
  }
  if (
    !is.null(sigma2) &&
      (!is.numeric(sigma2) || length(sigma2) != 1 || is.na(sigma2) || sigma2 <= 0)
  ) {
    cli::cli_abort("{.arg sigma2} must be {.code NULL} or one positive number.")
  }
  if (
    !is.numeric(trend_scale) || length(trend_scale) != 1 ||
      is.na(trend_scale) || trend_scale <= 0
  ) {
    cli::cli_abort("{.arg trend_scale} must be one positive number.")
  }
  .check_flag(print)
  tree <- .check_tree(tree, positive = TRUE)
  data <- .validate_data(data, tree)

  if (is.null(sigma2)) {
    cli::cli_progress_step("Fitting Brownian motion with {.fn geiger::fitContinuous}")
    bm <- .fit_bm(tree, data)
  } else {
    bm <- tibble::tibble(sigma2 = sigma2, root = NA_real_, loglik = NA_real_)
  }

  branches <- tibble::tibble(
    parent = tree$edge[, 1],
    child = tree$edge[, 2],
    branch_length = tree$edge.length,
    beta = 2 * sqrt(3 * bm$sigma2 * tree$edge.length)
  )

  cli::cli_progress_step("Fitting the distributions")
  fits <- .fit_beta_dists(branches$beta)
  fits$threshold <- purrr::map_dbl(fits$prior, \(p) {
    tryCatch(.fabric_beta_threshold(p, cost), error = \(e) NA_real_)
  })
  fits$best <- seq_len(nrow(fits)) == which.max(fits$loglik)
  fits <- fits[c(
    "distribution", "loglik", "best", "shape", "scale", "meanlog", "sdlog",
    "mode", "prior", "threshold"
  )]
  densities <- .beta_densities(fits, branches$beta)
  trend <- .trend_prior(tree, bm$sigma2, trend_scale)
  cli::cli_progress_done()

  best <- fits[fits$best, ]
  result <- structure(
    list(
      priors = list(beta = best$prior, trend = trend$prior),
      threshold = best$threshold,
      fits = fits,
      trend = trend,
      bm = bm,
      branches = branches,
      densities = densities
    ),
    class = "sewist_priors",
    cost = cost
  )
  if (print) {
    print(result)
  }
  if (is.na(best$threshold)) {
    usable <- fits[!is.na(fits$threshold), ]
    usable <- usable[which.max(usable$loglik), ]
    cli::cli_warn(c(
      "The best beta prior, {.val {best$prior}}, has a shape below 1, so {.fn fit_fabric} can't use it.",
      "i" = if (nrow(usable) == 1) {
        "The best beta prior that you can use is {.val {usable$prior}}."
      }
    ))
  }
  invisible(result)
}

# Internals --------------------------------------------------------------

#' Calculate the densities of the fitted distributions on a grid
#'
#' @param fits The `fits` tibble of `tune_priors()`.
#' @param beta A numeric vector. The expected changes of the branches.
#' @return A tibble with the columns `distribution`, `x` and `density`.
#' @noRd
.beta_densities <- function(fits, beta) {
  x <- seq(0, max(beta) * 1.25, length.out = 501)[-1]
  density <- purrr::map(seq_len(nrow(fits)), \(i) {
    switch(fits$distribution[[i]],
      gamma = stats::dgamma(x, shape = fits$shape[[i]], scale = fits$scale[[i]]),
      weibull = stats::dweibull(x, shape = fits$shape[[i]], scale = fits$scale[[i]]),
      lognormal = stats::dlnorm(x, meanlog = fits$meanlog[[i]], sdlog = fits$sdlog[[i]])
    )
  })
  tibble::tibble(
    distribution = rep(fits$distribution, each = length(x)),
    x = rep(x, times = nrow(fits)),
    density = unlist(density)
  )
}

#' Fit gamma, Weibull and lognormal distributions by maximum likelihood
#'
#' The location is fixed at 0, as in `FabricUniversalPrior.py` (scipy.stats
#' `fit(..., floc = 0)`).
#'
#' @param x A numeric vector of positive values.
#' @return A tibble with one row for each distribution and the columns
#'   `distribution`, `loglik`, `shape`, `scale`, `meanlog`, `sdlog`, `mode`
#'   and `prior`.
#' @noRd
.fit_beta_dists <- function(x) {
  mean_log <- mean(log(x))

  # Gamma: solve log(k) - digamma(k) = log(mean(x)) - mean(log(x)) for k.
  s <- log(mean(x)) - mean_log
  g_shape <- stats::uniroot(
    \(k) log(k) - digamma(k) - s,
    interval = c(1e-6, 1e6),
    tol = 1e-12
  )$root
  g_scale <- mean(x) / g_shape

  # Weibull: solve the profile score equation for the shape k. Divide x by
  # its maximum first, so that y^k can't overflow. The shape does not change.
  y <- x / max(x)
  log_y <- log(y)
  w_score <- function(k) {
    yk <- y^k
    sum(yk * log_y) / sum(yk) - 1 / k - mean(log_y)
  }
  w_shape <- stats::uniroot(w_score, interval = c(0.01, 100), tol = 1e-12)$root
  w_scale <- max(x) * mean(y^w_shape)^(1 / w_shape)

  # Lognormal: closed form.
  l_meanlog <- mean_log
  l_sdlog <- sqrt(mean((log(x) - mean_log)^2))

  num <- \(v) format(signif(v, 6), scientific = FALSE, trim = TRUE)
  tibble::tibble(
    distribution = c("gamma", "weibull", "lognormal"),
    loglik = c(
      sum(stats::dgamma(x, shape = g_shape, scale = g_scale, log = TRUE)),
      sum(stats::dweibull(x, shape = w_shape, scale = w_scale, log = TRUE)),
      sum(stats::dlnorm(x, meanlog = l_meanlog, sdlog = l_sdlog, log = TRUE))
    ),
    shape = c(g_shape, w_shape, NA),
    scale = c(g_scale, w_scale, NA),
    meanlog = c(NA, NA, l_meanlog),
    sdlog = c(NA, NA, l_sdlog),
    mode = c(
      if (g_shape < 1) 0 else (g_shape - 1) * g_scale,
      if (w_shape < 1) 0 else w_scale * ((w_shape - 1) / w_shape)^(1 / w_shape),
      exp(l_meanlog - l_sdlog^2)
    ),
    prior = c(
      paste("gamma", num(g_shape), num(g_scale)),
      paste("weibull", num(w_scale), num(w_shape)),
      paste("lognormal", num(l_meanlog), num(l_sdlog))
    )
  )
}

#' Calculate the trend prior from Brownian motion
#'
#' The standard deviation is `scale * sqrt(sigma2 / T)`, with `T` the mean
#' distance from the root to the tips.
#'
#' @param tree The checked `ape::phylo` tree.
#' @param sigma2 A positive number. The Brownian motion rate.
#' @param scale A positive number. The multiplier of the standard deviation.
#' @return A tibble with the columns `sigma2`, `tree_height`, `scale`, `sd` and
#'   `prior`.
#' @noRd
.trend_prior <- function(tree, sigma2, scale) {
  n_tips <- length(tree$tip.label)
  height <- mean(ape::node.depth.edgelength(tree)[seq_len(n_tips)])
  sd <- scale * sqrt(sigma2 / height)
  tibble::tibble(
    sigma2 = sigma2,
    tree_height = height,
    scale = scale,
    sd = sd,
    prior = paste("normal 0", format(signif(sd, 6), scientific = FALSE, trim = TRUE))
  )
}
