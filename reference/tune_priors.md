# Find priors for the Fabric betas and the global trend

`tune_priors()` finds a prior for the betas and a prior for the global
trend of the Fabric model. It fits Brownian motion by maximum likelihood
with
[`geiger::fitContinuous()`](https://rdrr.io/pkg/geiger/man/fitContinuous.html)
to get the rate, sigma^2. Then it scales both priors to what Brownian
motion would do on the tree.

For the betas, the function uses the method of `FabricUniversalPrior.py`
from FabricTools:

1.  For each branch, calculate the expected change under Brownian
    motion, `2 * sqrt(3 * sigma^2 * t)`. `t` is the length of the
    branch.

2.  Fit a gamma, a Weibull and a lognormal distribution to these changes
    by maximum likelihood.

3.  Select the distribution with the highest log-likelihood.

For the trend, the function uses a normal prior with a mean of 0 and a
standard deviation of `trend_scale * sqrt(sigma^2 / T)`. `T` is the mean
distance from the root to the tips.

Give the result to
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
in `priors = result$priors`.

## Usage

``` r
tune_priors(tree, data, sigma2 = NULL, cost = 2, trend_scale = 1, print = TRUE)
```

## Arguments

- tree:

  A rooted, fully bifurcating
  [`ape::phylo`](https://rdrr.io/pkg/ape/man/read.tree.html) tree. All
  branch lengths must be more than 0.

- data:

  A data frame. The first column contains the species names. These names
  must be the same as the tip labels of `tree`. The second column
  contains the trait.

- sigma2:

  `NULL`, or a positive number. If `NULL`, the function calculates
  sigma^2 with
  [`geiger::fitContinuous()`](https://rdrr.io/pkg/geiger/man/fitContinuous.html).
  Otherwise, the function uses this value.

- cost:

  A number. The cost, in log units, of one beta at the highest point of
  the beta prior. The function uses it only to show the threshold of
  each beta prior. Give the same value to `beta_cost` in
  [`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md).

- trend_scale:

  A positive number. The function multiplies the standard deviation of
  the trend prior by this number. Use a value more than 1 for a wider
  prior.

- print:

  `TRUE` or `FALSE`. If `TRUE`, the function shows the priors in the
  console.

## Value

A list, invisibly, with these elements:

- `priors`: A list with the prior strings `beta` (the best distribution)
  and `trend`. Give it to
  [`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md).

- `threshold`: The threshold of the best beta prior, or `NA`.

- `fits`: A tibble with one row for each beta distribution and the
  columns `distribution`, `loglik`, `best`, `shape`, `scale`, `meanlog`,
  `sdlog`, `mode`, `prior` and `threshold`.

- `trend`: A tibble with the columns `sigma2`, `tree_height` (`T`),
  `scale` (`trend_scale`), `sd` and `prior`.

- `bm`: A tibble with the Brownian motion fit: `sigma2`, `root` and
  `loglik`. `root` and `loglik` are `NA` if you gave `sigma2`.

- `branches`: A tibble with one row for each branch and the columns
  `parent`, `child`, `branch_length` and `beta` (the expected change).

- `densities`: A tibble with the density of each beta distribution on a
  grid of values, for plots. The columns are `distribution`, `x` and
  `density`.

## Beta prior

The threshold is `-cost - log(max density)`.
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
calculates it in the same way from `beta_cost`. It makes the cost of a
beta exactly `cost` at the most probable value of the prior, and more
for all the other values. The threshold is thus different for each
distribution. A gamma or Weibull prior with a shape below 1 has no
highest point, so it has no threshold. You can't use such a prior with
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md).
If the best prior has this problem, the function tells you the best
prior that you can use.

The `Fabric` command of BayesTraits uses a flat threshold of -2 in place
of this calculation. The cost of a beta is then `2 - log(max density)`,
which is usually not 2.

The parameters in the prior strings are in the order that BayesTraits
expects: gamma shape and scale; Weibull scale and shape; lognormal mean
and standard deviation of the log values.

## Trend prior

Pagel et al. (2022) used a normal prior with a standard deviation of
0.1, and BayesTraits uses a standard deviation of 1. These values do not
change with the units of the trait or the tree. The trend prior of
`tune_priors()` does change with them. It is a method of sewist, not of
Pagel et al.

The trend is a change of the trait mean for each unit of time. Over the
depth of the tree, `T`, a trend of `sqrt(sigma^2 / T)` moves the mean as
much as the typical random change under Brownian motion,
`sqrt(sigma^2 * T)`. With `trend_scale = 1`, 95% of the prior is between
trends that move the mean by 2 times this random change in each
direction.

If the tree is not ultrametric and the data have a real trend, the
Brownian motion fit includes part of the trend in sigma^2. Then the
prior is a little wider.

## References

Pagel, M., O'Donovan, C., & Meade, A. (2022). General statistical model
shows that macroevolutionary patterns and processes are consistent with
Darwinian gradualism. *Nature Communications*, 13, 1113.

## See also

[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
to fit the model with the priors.

## Examples

``` r
if (FALSE) { # \dontrun{
tp <- tune_priors(diplocentrus$tree, diplocentrus$data)
tp$fits

fit <- fit_fabric(
  diplocentrus$tree,
  diplocentrus$data,
  priors = tp$priors,
  iterations = 1e6,
  burnin = 1e5,
  sample = 1000
)
} # }
```
