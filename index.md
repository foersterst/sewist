# sewist

sewist runs the Fabric model of
[BayesTraits](http://www.evolution.reading.ac.uk/BayesTraits.md) from R.
It checks the data, helps you choose priors, prepares the input files,
runs the MCMC chains in parallel, checks their convergence and
summarises the results.

## Installation

Install sewist from GitHub with pak:

``` r

# install.packages("pak")
pak::pak("foersterst/sewist")
```

sewist uses two external programs: BayesTraits V5 and
FabricPostProcessor. Install them one time with:

``` r

library(sewist)

check_software() # shows which programs sewist can find
install_software() # downloads the missing programs
```

If the programs are already on your computer, give their folders with
[`set_software_path()`](https://foersterst.github.io/sewist/reference/set_software_path.md).

## Example

Fit the Fabric model to the carapace length of 21 *Diplocentrus*
scorpion species:

``` r

data("diplocentrus")

# check and fix the data and the tree
checked <- check_data(diplocentrus$data, diplocentrus$tree)

# find priors for the betas and the global trend
pr <- tune_priors(checked$tree, checked$data)

# Fabric model with no global trend
fit <- fit_fabric(
  tree = checked$tree,
  data = checked$data,
  betas = TRUE, 
  scalars = TRUE,
  trend = FALSE,
  priors = list(beta = pr$priors$beta),
  n_chains = 4,
  iterations = 1e6,
  burnin = 1e5,
  sample = 1000,
  stones = c(100, 1000),
  dir = "fabric",
  lock_model = TRUE, 
  beta_cost = 2, 
  prefix = "myFabric"
)

# summarise the chains and check convergence
summarise_log(fit$path[fit$file == "Log"])

# summarise stones
summarise_stones(fit$path[fit$file == "Stones"])
```

[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
also fits the other models of the Fabric family by enabling/disabling
arguments `betas`, `scalars` and `trend`. For a model with a trend, use
both priors: `priors = pr$priors`.

| Model                  | `betas` | `scalars` | `trend` |
|------------------------|---------|-----------|---------|
| BM                     | FALSE   | FALSE     | FALSE   |
| Betas only             | TRUE    | FALSE     | FALSE   |
| Scalars only           | FALSE   | TRUE      | FALSE   |
| Fabric                 | TRUE    | TRUE      | FALSE   |
| Fabric + Global trend  | TRUE    | TRUE      | TRUE    |
| Scalars + Global trend | FALSE   | TRUE      | TRUE    |

See Table 1 in Pagel et
al. ([2022](https://www.nature.com/articles/s41467-022-28595-z)) for an
example.

Visit the [package website](https://foersterst.github.io/sewist/), or my
[personal website](https://foersterst.github.io) for more.

## Citation

If you use sewist, please cite the package, BayesTraits and the model
that you fit.

sewist:

> Foerster, S. I. A. (2026). *sewist: R Interface to the Fabric Models
> of BayesTraits*. R package version 0.0.0.9000.
> <https://github.com/foersterst/sewist>

BayesTraits:

> Pagel, M., Meade, A., & Barker, D. (2004). Bayesian estimation of
> ancestral character states on phylogenies. *Systematic Biology*,
> 53(5), 673–684. <https://doi.org/10.1080/10635150490522232>

Fabric model:

> Pagel, M., O’Donovan, C., & Meade, A. (2022). General statistical
> model shows that macroevolutionary patterns and processes are
> consistent with Darwinian gradualism. *Nature Communications*, 13(1),
> 1113. <https://doi.org/10.1038/s41467-022-28595-z>

Fabric Regression model:

> Pagel, M., & Meade, A. (2025). Trait macroevolution in the presence of
> covariates. *Nature Communications*, 16(1).
> <https://doi.org/10.1038/s41467-025-59836-6>
