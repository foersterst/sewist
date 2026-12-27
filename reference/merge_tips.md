# Remove sister species that have very short terminal branches

`merge_tips()` removes the species that have a very short terminal
branch. With the default `method = "drop_short"`, it removes every
species whose terminal branch is shorter than `threshold`. This is the
procedure of the BayesTraits manual.

The other methods keep more of the data. They find pairs of sister
species in which both terminal branches are shorter than `threshold`,
and for each pair they keep one tip or no tip, as `method` tells them.
They repeat this until no pair of sister species has two branches that
are shorter than `threshold`. A short branch whose sister is a long
branch or a clade stays in the tree.

Use the function if the Fabric models have problems with very short
terminal branches in your tree.

## Usage

``` r
merge_tips(
  tree,
  data,
  threshold,
  method = c("drop_short", "drop_avg", "drop_x0", "drop_tip", "drop_cherry"),
  print = TRUE
)
```

## Arguments

- tree:

  A rooted, fully bifurcating
  [`ape::phylo`](https://rdrr.io/pkg/ape/man/read.tree.html) tree with
  branch lengths.

- data:

  A data frame. The first column contains the species names. The second
  column contains the trait. The species must be the same as the tips of
  `tree`. Use
  [`check_data()`](https://foersterst.github.io/sewist/reference/check_data.md)
  first.

- threshold:

  A number that is more than 0. The function uses a pair of sister
  species if both terminal branches are shorter than this number. Give
  it in the units of the branch lengths of `tree`.

- method:

  A string. What the function removes:

  - `"drop_short"`: Every species whose terminal branch is shorter than
    `threshold`. This method does not use pairs.

  The other methods use pairs of sister species. For each pair:

  - `"drop_avg"`: Keep one tip and give it the mean of the values of the
    species in it.

  - `"drop_x0"`: Keep the species whose value is nearest to `x0`, the
    root value of the Brownian motion fit. Remove the other species.

  - `"drop_tip"`: Keep one species of the pair at random. Remove the
    other species.

  - `"drop_cherry"`: Remove both species of the pair.

- print:

  `TRUE` or `FALSE`. If `TRUE`, the function shows a summary of the
  changes in the console.

## Value

A list, invisibly, with these elements:

- `original_data`: A tibble with the columns `species`, `anc_node`,
  `branch_length` and `trait`, one row for each species of the input.
  The rows go from the shortest branch to the longest branch.

- `merged_data`: A tibble with the columns `species`, `trait` and
  `anc_node`, one row for each tip that stays. The rows are in the order
  of the tips of `pruned_tree`. With `method = "drop_avg"`, `trait` is
  the mean of the species in the tip. With the other methods, it is the
  value of the species that stays.

- `pruned_tree`: The tree with the merged tips.

`anc_node` is the index of the node that is the ancestor of the species.
The indices of `original_data` are those of `tree`, and the indices of
`merged_data` are those of `pruned_tree`. The two sets of indices are
therefore different.

Use `merged_data` and `pruned_tree` in
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md).
[`fit_fabric()`](https://foersterst.github.io/sewist/reference/fit_fabric.md)
reads the species from the first column and the trait from the second
column, and tells you that it ignores `anc_node`.

## Details

The BayesTraits manual says that very short terminal branches can cause
problems in the Fabric models, but it does not give a threshold. Look at
the `branch_length` column of `original_data` to select one.

The four pair methods use a pair only if both terminal branches are
shorter than `threshold`. Thus, they do not touch a species with a long
branch. A short branch whose sister is a long branch or a clade stays in
the tree, and the summary shows these branches. `"drop_short"` does not
keep any short terminal branch.

The BayesTraits manual says that a very short terminal branch can make
the variance of the model too large, because a change on a short branch
is a fast change. It tells you to remove the species with these
branches, which is what `"drop_short"` does.

## The methods

`"drop_short"` removes every species with a short terminal branch, and
thus it can remove a species whose sister has a long branch. It is the
method of the BayesTraits manual, and the only method that leaves no
terminal branch shorter than `threshold`. It does not change the values
that stay. It is the default, because a short terminal branch that stays
can make the variance of the model too large.

`"drop_avg"` keeps all the data, but it makes the variance of the trait
smaller, because a mean varies less than the values that make it.

`"drop_x0"` removes the species of each pair that is further from the
root value `x0` of
[`geiger::fitContinuous()`](https://rdrr.io/pkg/geiger/man/fitContinuous.html).
The function fits Brownian motion one time, on the tree and the data
that you give it, before it removes anything. This method removes the
more extreme species of each pair. Thus, it can also remove the large
changes that the Fabric models look for. Use it only if you think that
the extreme value is an error.

`"drop_tip"` keeps one species at random. Use
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the function
for the same result each time. This method does not move the values
towards the mean, but a different seed gives a different data set.

`"drop_cherry"` removes both species. Of the pair methods, this one
removes the most data, but it does not change the values that stay.

[`ape::drop.tip()`](https://rdrr.io/pkg/ape/man/drop.tip.html) joins the
branches. The branch of the new tip is therefore the branch of the
species that stays, plus the branch that goes to the two species. The
new branch is longer than the two branches that it replaces, so the
function always stops.

The node indices come from the tree in cladewise order, as
[`ape::read.tree()`](https://rdrr.io/pkg/ape/man/read.tree.html) gives
it. The merges change the indices, because they remove tips and nodes.
Thus, use the `anc_node` column of `merged_data` with `pruned_tree`, and
the `anc_node` column of `original_data` with `tree`.

The new tip keeps the name of the first species of the pair in
alphabetical order (C locale), as in
[`check_data()`](https://foersterst.github.io/sewist/reference/check_data.md).
If the function merges a tip again, the value of the new tip is the mean
of all the original species in it, not the mean of the means.

## See also

[`check_data()`](https://foersterst.github.io/sewist/reference/check_data.md)
to make the data and the tree agree before you use this function.

## Examples

``` r
merged <- merge_tips(diplocentrus$tree, diplocentrus$data, threshold = 2)
#> ✔ No terminal branch is shorter than 2. The data and the tree did not change.
merged$original_data
#> # A tibble: 21 × 4
#>    species                         anc_node branch_length trait
#>    <chr>                              <int>         <dbl> <dbl>
#>  1 DIPL_Diplocentrus_cozumel             38          8.32 0.834
#>  2 DIPL_Diplocentrus_reddelli            38          8.32 0.580
#>  3 DIPL_Diplocentrus_formosus            41         10.6  0.895
#>  4 DIPL_Diplocentrus_tehuano             41         10.6  0.845
#>  5 DIPL_Diplocentrus_hoffmanni           25         11.9  0.841
#>  6 DIPL_Diplocentrus_rectimanus          25         11.9  0.830
#>  7 DIPL_Diplocentrus_keyserlingii        27         12.4  0.719
#>  8 DIPL_Diplocentrus_sagittipalpus       27         12.4  0.806
#>  9 DIPL_Diplocentrus_mitlae              28         12.7  0.803
#> 10 DIPL_Diplocentrus_sissomi             28         12.7  0.809
#> # ℹ 11 more rows
```
