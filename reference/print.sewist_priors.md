# Show the priors

This method shows the result of
[`tune_priors()`](https://foersterst.github.io/sewist/reference/tune_priors.md)
in two sections. The beta prior section shows a table with the
log-likelihood, the mode and the prior string of each distribution, and
the threshold below it. The best distribution is in green. The trend
prior section shows the trend prior and how the function calculated it.
At the end, the method shows the code for the priors in
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md).

## Usage

``` r
# S3 method for class 'sewist_priors'
print(x, ...)
```

## Arguments

- x:

  The result of
  [`tune_priors()`](https://foersterst.github.io/sewist/reference/tune_priors.md).

- ...:

  Not used.

## Value

`x`, invisibly.
