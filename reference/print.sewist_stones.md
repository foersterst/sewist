# Show the summary of the log marginal likelihoods

This method shows a summary of the result of
[`summarise_stones()`](https://foersterst.github.io/sewist/reference/summarise_stones.md):
the log marginal likelihood of each chain, the mean, the standard error
of the mean, the standard deviation, the minimum, the maximum and the
range. It also shows the chain that is most different from the mean.

If the tibble does not have the columns `chain` and `lml`, the method
shows the tibble as usual.

## Usage

``` r
# S3 method for class 'sewist_stones'
print(x, ...)
```

## Arguments

- x:

  The result of
  [`summarise_stones()`](https://foersterst.github.io/sewist/reference/summarise_stones.md).

- ...:

  Not used.

## Value

`x`, invisibly.
