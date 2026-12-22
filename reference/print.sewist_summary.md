# Show the summary of the parameters

This method shows the pooled results of
[`summarise_log()`](https://foersterst.github.io/sewist/reference/summarise_log.md)
as a table: for each parameter, the mean, the median, the standard
deviation, the standard deviation of the chain means (SD chains), the
median absolute deviation, the credible interval, the two effective
sample sizes and R-hat. The statistics have 4 significant digits. The
method shows in yellow the values that do not agree with the
recommendations of Vehtari et al. (2021): an effective sample size below
400, or an R-hat of more than 1.01.

## Usage

``` r
# S3 method for class 'sewist_summary'
print(x, ...)
```

## Arguments

- x:

  The result of
  [`summarise_log()`](https://foersterst.github.io/sewist/reference/summarise_log.md).

- ...:

  Not used.

## Value

`x`, invisibly.
