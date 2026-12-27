# The models of the Fabric family

The six models that
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
can fit, and the arguments that select each one. Use this table to run
all the models in a loop, or to give a short name to the output folder
of each model.

## Usage

``` r
fabric_models
```

## Format

A tibble with 6 rows and 4 columns:

- `slug`:

  A short name of the model, with no spaces: `"brownian"`,
  `"betas_only"`, `"scalars_only"`, `"fabric"`, `"fabric_trend"` or
  `"scalars_trend"`. Use it for file names and folder names. The name
  that
  [`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
  shows and puts in its `model` column is different: for example
  `"Fabric + trend"` for the slug `"fabric_trend"`.

- `betas`:

  `TRUE` or `FALSE`. The value of the `betas` argument of
  [`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
  for this model.

- `scalars`:

  `TRUE` or `FALSE`. The value of the `scalars` argument.

- `trend`:

  `TRUE` or `FALSE`. The value of the `trend` argument. A trend needs
  scalars, so the table has no model with a trend and no scalars.

## Source

The model family of Pagel, M., O'Donovan, C., & Meade, A. (2022).
General statistical model shows that macroevolutionary patterns and
processes are consistent with Darwinian gradualism. *Nature
Communications*, 13, 1113. https://doi.org/10.1038/s41467-022-28595-z

The table gives the same six combinations as the `betas`, `scalars` and
`trend` arguments of
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md).

## See also

[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md),
which fits these models.

## Examples

``` r
fabric_models
#> # A tibble: 6 × 4
#>   slug          betas scalars trend
#>   <chr>         <lgl> <lgl>   <lgl>
#> 1 brownian      FALSE FALSE   FALSE
#> 2 betas_only    TRUE  FALSE   FALSE
#> 3 scalars_only  FALSE TRUE    FALSE
#> 4 fabric        TRUE  TRUE    FALSE
#> 5 fabric_trend  TRUE  TRUE    TRUE 
#> 6 scalars_trend FALSE TRUE    TRUE 

# the arguments of one model
m <- fabric_models[fabric_models$slug == "fabric", ]
m$betas
#> [1] TRUE
m$scalars
#> [1] TRUE
m$trend
#> [1] FALSE
```
