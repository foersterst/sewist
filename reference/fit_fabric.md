# Fit a model of the Fabric family in BayesTraits

`fit_fabric()` writes the BayesTraits V5 input files for one model of
the Fabric family. Then it runs one or more MCMC chains in parallel. The
model depends on `betas`, `scalars` and `trend`:

|                   |         |           |         |
|-------------------|---------|-----------|---------|
| Model             | `betas` | `scalars` | `trend` |
| `Brownian motion` | `FALSE` | `FALSE`   | `FALSE` |
| `Betas only`      | `TRUE`  | `FALSE`   | `FALSE` |
| `Scalars only`    | `FALSE` | `TRUE`    | `FALSE` |
| `Fabric`          | `TRUE`  | `TRUE`    | `FALSE` |
| `Fabric + trend`  | `TRUE`  | `TRUE`    | `TRUE`  |
| `Scalars + trend` | `FALSE` | `TRUE`    | `TRUE`  |

The function does not do a check of convergence and does not
post-process the output. Use the paths in the result for these steps.

## Usage

``` r
fit_fabric(
  tree,
  data,
  betas = TRUE,
  scalars = TRUE,
  trend = TRUE,
  priors = list(),
  beta_cost = 2,
  scalar_cost = NULL,
  n_chains = 1,
  ncores = min(n_chains, max(1, parallel::detectCores() - 1, na.rm = TRUE)),
  iterations,
  burnin,
  sample,
  stones = NULL,
  lock_model = FALSE,
  seed = NULL,
  save_trees = FALSE,
  prefix = "fabric",
  dir = tempdir(),
  rundir = TRUE,
  overwrite = FALSE,
  append = FALSE,
  run = TRUE
)
```

## Arguments

- tree:

  A rooted, fully bifurcating
  [`ape::phylo`](https://rdrr.io/pkg/ape/man/read.tree.html) tree with
  branch lengths.

- data:

  A data frame. The first column contains the species names. These names
  must be the same as the tip labels of `tree`. The second column
  contains the trait.

- betas, scalars, trend:

  `TRUE` or `FALSE`. Use directional changes (betas), changes in
  evolvability (rate scalars) and a global trend. If all three are
  `FALSE`, the function fits Brownian motion.

- priors:

  A named list of BayesTraits prior strings, with the elements `beta`,
  `scalar` and `trend`. For example,
  `list(beta = "weibull 0.25 1.5", trend = "normal 0 0.0018")`. You must
  give `beta` when `betas = TRUE`. The default of `scalar` is
  `"gamma 1.2 5.0"`. The default of `trend` is `"normal 0 1"`. These are
  the BayesTraits defaults.

- beta_cost:

  A number. The cost, in log units, of one beta at the highest point of
  the beta prior. The BayesTraits manual recommends a cost of 2 or more.
  The function changes the cost into the BayesTraits threshold,
  `-beta_cost - log(max density)`, and writes it in the
  `RJThreshold FabricBeta` command. The threshold makes the cost of a
  beta exactly `beta_cost` at the most probable value of the prior, and
  more for all the other values. The `Fabric` command of BayesTraits
  uses a flat threshold of -2 in place of this calculation, so a sewist
  run is not the same as a BayesTraits run with the same number. This
  works for gamma, Weibull, lognormal, uniform and exponential priors.
  The function uses `beta_cost` only when `betas = TRUE`.

- scalar_cost:

  `NULL`, or a number. The cost, in log units, of one scalar at the
  highest point of the scalar prior, in the same way as `beta_cost`. If
  `NULL`, the function writes no `RJThreshold Node` command, so
  BayesTraits uses a threshold of 0 and the cost of a scalar is
  `-log(max density)` of the scalar prior, which is 2.05 for the default
  `"gamma 1.2 5.0"`. Give `scalar_cost = beta_cost` to make a beta and a
  scalar equally costly, as Pagel et al. (2022) did. The function uses
  `scalar_cost` only when `scalars = TRUE`.

- n_chains:

  A whole number. The number of independent MCMC chains.

- ncores:

  A whole number. The number of chains to run at the same time.

- iterations:

  A whole number. The number of MCMC iterations after the burn-in.
  BayesTraits counts the burn-in in its `Iterations` command, so the
  function gives `iterations + burnin` to that command.

- burnin:

  A whole number. The number of burn-in iterations.

- sample:

  A whole number. The sampling frequency.

- stones:

  `NULL` for no stepping-stone sampler. Otherwise, a numeric vector of
  length 2: the number of stones and the number of iterations for each
  stone.

- lock_model:

  `TRUE` or `FALSE`. If `TRUE`, the stepping-stone sampler uses the
  model of the last sample of the chain (the number and positions of the
  betas and scalars). This is the BayesTraits `RJLockModel` command. The
  BayesTraits manual recommends it, with 10 to 20 chains to show the
  range of the log marginal likelihoods. The function uses `lock_model`
  only with `stones` and with betas or scalars.

- seed:

  `NULL`, or one seed for each chain. If `NULL`, the function gets the
  seeds from the R random number generator. The seeds are in the input
  files.

- save_trees:

  `TRUE` or `FALSE`. If `TRUE`, BayesTraits saves the tree of each
  sample (the `Output.trees` file).

- prefix:

  A string. The prefix of the output files. Use only letters, digits,
  `_`, `.` and `-`.

- dir:

  A string. The folder for the output files. The default is the
  temporary folder of the R session. R deletes that folder when the
  session stops.

- rundir:

  `TRUE` or `FALSE`. The layout of the output files. See the section
  "Output files".

- overwrite:

  `TRUE` or `FALSE`. If `TRUE`, the function replaces the output files
  that exist. If `FALSE`, the function stops with an error if the output
  files exist.

- append:

  `TRUE` or `FALSE`. If `TRUE`, the function adds `n_chains` new chains
  to the chains that exist in `dir` with the same `prefix` and `rundir`.
  See the section "Add chains".

- run:

  `TRUE` or `FALSE`. If `FALSE`, the function does not run BayesTraits.
  It only finds the output files of an earlier run with the same
  arguments. Set `n_chains` to the total number of chains.

## Value

A tibble with one row for each file of each chain. The data file and the
tree file have one row for each chain too. The tibble has these columns:

- `model`: The name of the model. See the table in the description.

- `chain`: The number of the chain.

- `file`: The type of file: `"data"`, `"tree"`, `"infile"`, `"Log"`,
  `"VarRates"`, `"Stones"`, `"Schedule"`, `"Output"` or `"stdout"`.

- `path`: The full path of the file.

## Output files

If `rundir = TRUE`, each chain has its own folder in `dir`: `run01`,
`run02`, and so on. The names of the files start with `prefix`. For
example, `run01/<prefix>-Log.txt` and `run01/<prefix>-VarRates.txt`.

If `rundir = FALSE`, all the files are in `dir`. The names of the files
start with a tag for the chain and then `prefix`. For example,
`r01-<prefix>-Log.txt` and `r01-<prefix>-VarRates.txt`.

Each chain has these files:

- `infile`: The commands for BayesTraits.

- `stdout`: The screen output of BayesTraits.

- `Log`: The MCMC samples.

- `Schedule`: The acceptance rates of the MCMC proposals.

- `VarRates`: The betas and scalars. Not for Brownian motion.

- `Stones`: The stepping-stone sampler. Only with `stones`.

- `Output`: The trees that BayesTraits writes. BayesTraits writes this
  file with `save_trees = TRUE`, and also for some models, for example
  Fabric.

The function also writes one data file (`<prefix>-data.txt`) and one
tree file (`<prefix>-tree.nex`) for all the chains. If `rundir = TRUE`,
these files are in `run01`. If `rundir = FALSE`, they are in `dir`.

## Add chains

Use `append = TRUE` to add chains to a model that you fitted before, for
example when the chains did not converge. Use the same arguments as in
the first run, but set `n_chains` to the number of new chains. The new
chains get the next numbers. For example, if `run01` and `run02` exist,
the new chains are `run03`, `run04`, and so on.

Before it runs BayesTraits, the function makes sure that:

- The settings in the new input files are the same as in the input file
  of the first chain. The function ignores the `Seed` and `LogFile`
  lines.

- `data` and `tree` are the same as the data file and the tree file of
  the first run.

- The new seeds are different from the seeds of the existing chains.

The new chains use the data file and the tree file of the first run. The
result contains all the chains.

## See also

[`check_software()`](https://foersterst.github.io/sewist/reference/check_software.md)
to find BayesTraits.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- fit_fabric(
  tree = tree,
  data = dd,
  priors = list(beta = "gamma 4.08 0.0703", trend = "normal 0 0.0018"),
  beta_cost = 2,
  n_chains = 6,
  iterations = 10000000,
  burnin = 2000000,
  sample = 10000,
  stones = c(100, 10000),
  lock_model = TRUE,
  prefix = "fabric",
  dir = "bt/fabric"
)
fit[fit$file == "VarRates", ]
} # }
```
