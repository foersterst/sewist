# Summarise and check BayesTraits chains

`summarise_log()` reads the `Log` files of one or more MCMC chains. For
each parameter, it calculates summary statistics (the mean, the median,
the standard deviation, the median absolute deviation and a credible
interval) and the convergence diagnostics of the posterior package (the
Monte Carlo standard errors, the bulk and tail effective sample sizes
and R-hat). It does this for each chain and for all the chains together
(pooled).

## Usage

``` r
summarise_log(logfile, burnin = 0, prob = 0.95, print = TRUE)
```

## Arguments

- logfile:

  A character vector with the paths of the `Log` files, one for each
  chain. For example, the `path` column of the rows of
  [`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
  where `file` is `"Log"`.

- burnin:

  A number from 0 to less than 1. The proportion of the samples to
  remove from the start of each chain.

- prob:

  A number between 0 and 1. The probability of the credible interval.

- print:

  `TRUE` or `FALSE`. If `TRUE`, the function shows the pooled results in
  the console.

## Value

A list with two tibbles, invisibly:

- `per_chain`: One row for each parameter of each chain, with the
  columns `chain`, `parameter`, `mean`, `mcse_mean`, `median`,
  `mcse_median`, `sd`, `mad`, `lower`, `mcse_lower`, `upper`,
  `mcse_upper`, `ess_bulk`, `ess_tail` and `rhat`.

- `pooled`: The same columns, without `chain` and with `sd_chains` after
  `sd`. `sd_chains` is the standard deviation of the means of the
  chains. It is `NA` if there is only one chain.

## Details

The function uses only the parameters that change during the chains. It
does not use `Iteration` and `Tree No`. If the chains have different
numbers of samples, the function uses the first samples of each chain,
up to the number of samples of the shortest chain.

`burnin` removes the first `burnin` proportion of the samples of each
chain, before all the other steps. The default of 0 removes nothing,
because BayesTraits usually removes the burn-in before it writes the
`Log` file. Use `burnin` only if the chains need more burn-in than the
`burnin` argument of
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
gave them.

The credible interval goes from the `(1 - prob) / 2` quantile to the
`1 - (1 - prob) / 2` quantile, with
[`posterior::quantile2()`](https://mc-stan.org/posterior/reference/quantile2.html).

The diagnostics come from the posterior package:

- `ess_bulk` and `ess_tail` are the effective sample sizes of
  [`posterior::ess_bulk()`](https://mc-stan.org/posterior/reference/ess_bulk.html)
  and
  [`posterior::ess_tail()`](https://mc-stan.org/posterior/reference/ess_tail.html).
  `ess_bulk` shows how good the samples are for the centre of the
  posterior distribution, and `ess_tail` shows how good they are for the
  tails, and thus for the interval.

- The `mcse_` columns are the Monte Carlo standard errors of
  [`posterior::mcse_mean()`](https://mc-stan.org/posterior/reference/mcse_mean.html),
  [`posterior::mcse_median()`](https://mc-stan.org/posterior/reference/mcse_quantile.html)
  and
  [`posterior::mcse_quantile()`](https://mc-stan.org/posterior/reference/mcse_quantile.html).
  They are in the units of the parameter. A Monte Carlo standard error
  shows how much of the value comes from the length of the chains, and
  not from the data. Thus, it tells you how many digits of the value you
  can report, and if the ends of the interval are stable. Do not use
  these values if R-hat or the effective sample sizes show a problem,
  because then they are too small.

- `rhat` is the rank-normalized split R-hat of
  [`posterior::rhat()`](https://mc-stan.org/posterior/reference/rhat.html).
  For one chain, it compares the first half and the second half of that
  chain. For the pooled chains, it also compares the chains.

The pooled results use all the samples of all the chains together. Thus,
the pooled `sd` includes the variation within the chains and the
variation between the chains. The pooled `sd_chains` shows only the
variation between the chains. If the chains converged, `sd_chains` is
small in relation to `sd`.

In the console, the function shows in yellow the values that do not
agree with the recommendations of Vehtari et al. (2021): an effective
sample size below 400, or an R-hat of more than 1.01.

## References

Vehtari, A., Gelman, A., Simpson, D., Carpenter, B., and Burkner, P.-C.
(2021). Rank-normalization, folding, and localization: an improved R-hat
for assessing convergence of MCMC (with discussion). *Bayesian Analysis*
16(2), 667-718.
[doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)

## See also

[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
to make the `Log` files, and
[`summarise_stones()`](https://foersterst.github.io/sewist/reference/summarise_stones.md)
for the log marginal likelihoods.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- fit_fabric(tree, dd,
  priors = list(beta = "gamma 4.08 0.0703"),
  n_chains = 4, iterations = 1e6, burnin = 1e5, sample = 1000
)
summary <- summarise_log(fit$path[fit$file == "Log"])
summary$per_chain
} # }
```
