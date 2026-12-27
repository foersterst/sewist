#' The models of the Fabric family
#'
#' @description
#' The six models that [fit_fabric()] can fit, and the arguments that select
#' each one. Use this table to run all the models in a loop, or to give a
#' short name to the output folder of each model.
#'
#' @format A tibble with 6 rows and 4 columns:
#' \describe{
#'   \item{`slug`}{A short name of the model, with no spaces: `"brownian"`,
#'     `"betas_only"`, `"scalars_only"`, `"fabric"`, `"fabric_trend"` or
#'     `"scalars_trend"`. Use it for file names and folder names. The name
#'     that [fit_fabric()] shows and puts in its `model` column is different:
#'     for example `"Fabric + trend"` for the slug `"fabric_trend"`.}
#'   \item{`betas`}{`TRUE` or `FALSE`. The value of the `betas` argument of
#'     [fit_fabric()] for this model.}
#'   \item{`scalars`}{`TRUE` or `FALSE`. The value of the `scalars`
#'     argument.}
#'   \item{`trend`}{`TRUE` or `FALSE`. The value of the `trend` argument. A
#'     trend needs scalars, so the table has no model with a trend and no
#'     scalars.}
#' }
#'
#' @source The model family of Pagel, M., O'Donovan, C., & Meade, A. (2022).
#'   General statistical model shows that macroevolutionary patterns and
#'   processes are consistent with Darwinian gradualism. *Nature
#'   Communications*, 13, 1113. https://doi.org/10.1038/s41467-022-28595-z
#'
#'   The table gives the same six combinations as the `betas`, `scalars` and
#'   `trend` arguments of [fit_fabric()].
#'
#' @seealso [fit_fabric()], which fits these models.
#'
#' @examples
#' fabric_models
#'
#' # the arguments of one model
#' m <- fabric_models[fabric_models$slug == "fabric", ]
#' m$betas
#' m$scalars
#' m$trend
"fabric_models"

#' Carapace length and phylogeny of *Diplocentrus* scorpions
#'
#' @description
#' The carapace length of 21 species of the scorpion genus *Diplocentrus*, and
#' a time-calibrated phylogeny of these species. Use these data to try the
#' functions of sewist, for example [fit_fabric()].
#'
#' @format A list with two elements:
#' \describe{
#'   \item{`data`}{A tibble with 21 rows and 2 columns:
#'     \describe{
#'       \item{`species`}{The species name. The names are the same as the tip
#'         labels of `tree`.}
#'       \item{`log10_carL`}{The base-10 logarithm of the carapace length, in
#'         millimetres. The carapace length is from 2.05 mm to 9.20 mm.}
#'     }
#'   }
#'   \item{`tree`}{An `ape::phylo` tree with 21 tips. The tree is rooted, fully
#'     bifurcating and ultrametric. The branch lengths are in millions of
#'     years. The root is 53.27 million years before the present.}
#' }
#'
#' @source Foerster, S. Í. A. (2026). Biomechanical trade-offs and the
#'   evolutionary dynamics of weapon morphology: Phylogenetic comparative
#'   evidence from scorpion pincers. *Evolution*, qpag097.
#'   https://doi.org/10.1093/evolut/qpag097
#'
#' @examples
#' diplocentrus$data
#' ape::plot.phylo(diplocentrus$tree, cex = 0.6)
"diplocentrus"
