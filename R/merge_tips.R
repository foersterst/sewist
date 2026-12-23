#' Merge sister species that have very short terminal branches
#'
#' @description
#' `merge_tips()` finds pairs of sister species in which both terminal
#' branches are shorter than `threshold`. It replaces each pair with one tip.
#' The trait value of the new tip is the mean of the values of the species in
#' it. The function repeats this until no pair of sister species has two
#' branches that are shorter than `threshold`.
#'
#' Use the function if the Fabric models have problems with very short
#' terminal branches in your tree.
#'
#' @param tree A rooted, fully bifurcating `ape::phylo` tree with branch
#'   lengths.
#' @param data A data frame. The first column contains the species names. The
#'   second column contains the trait. The species must be the same as the
#'   tips of `tree`. Use [check_data()] first.
#' @param threshold A number that is more than 0. The function merges two
#'   sister species if both terminal branches are shorter than this number.
#'   Give it in the units of the branch lengths of `tree`.
#' @param print `TRUE` or `FALSE`. If `TRUE`, the function shows a summary of
#'   the changes in the console.
#'
#' @details
#' The BayesTraits manual says that very short terminal branches can cause
#' problems in the Fabric models, but it does not give a threshold. Look at
#' the `branch_length` column of `original_data` to select one.
#'
#' The function merges two species only if both terminal branches are shorter
#' than `threshold`. Thus, it does not put a species with a long branch
#' together with a species with a short branch. A short branch whose sister is
#' a long branch or a clade stays in the tree. The summary shows these
#' branches.
#'
#' [ape::drop.tip()] joins the branches. The branch of the new tip is
#' therefore the branch of the species that stays, plus the branch that goes
#' to the two species. The new branch is longer than the two branches that it
#' replaces, so the function always stops.
#'
#' The node indices come from the tree in cladewise order, as [ape::read.tree()]
#' gives it. The merges change the indices, because they remove tips and nodes.
#' Thus, use the `anc_node` column of `merged_data` with `pruned_tree`, and the
#' `anc_node` column of `original_data` with `tree`.
#'
#' The new tip keeps the name of the first species of the pair in alphabetical
#' order (C locale), as in [check_data()]. If the function merges a tip again,
#' the value of the new tip is the mean of all the original species in it, not
#' the mean of the means.
#'
#' @return A list, invisibly, with these elements:
#'   * `original_data`: A tibble with the columns `species`, `anc_node`,
#'     `branch_length` and `trait`, one row for each species of the input. The
#'     rows go from the shortest branch to the longest branch.
#'   * `merged_data`: A tibble with the columns `species`, `trait` and
#'     `anc_node`, one row for each tip after the merges. The rows are in the
#'     order of the tips of `pruned_tree`.
#'   * `pruned_tree`: The tree with the merged tips.
#'
#'   `anc_node` is the index of the node that is the ancestor of the species.
#'   The indices of `original_data` are those of `tree`, and the indices of
#'   `merged_data` are those of `pruned_tree`. The two sets of indices are
#'   therefore different.
#'
#'   Use `merged_data` and `pruned_tree` in [fit_fabric()]. `fit_fabric()`
#'   reads the species from the first column and the trait from the second
#'   column, and tells you that it ignores `anc_node`.
#'
#' @seealso [check_data()] to make the data and the tree agree before you use
#'   this function.
#'
#' @export
#' @examples
#' merged <- merge_tips(diplocentrus$tree, diplocentrus$data, threshold = 2)
#' merged$original_data
merge_tips <- function(tree, data, threshold, print = TRUE) {
  tree <- .check_tree(tree)
  data <- .validate_data(data, tree)
  if (
    !is.numeric(threshold) ||
      length(threshold) != 1 ||
      is.na(threshold) ||
      threshold <= 0
  ) {
    cli::cli_abort("{.arg threshold} must be one number that is more than 0.")
  }
  .check_flag(print)

  traits <- stats::setNames(data$trait, data$species)
  lengths_before <- .tip_lengths(tree)
  original_data <- tibble::tibble(
    species = names(lengths_before),
    anc_node = unname(.tip_parents(tree)),
    branch_length = unname(lengths_before),
    trait = unname(traits[names(lengths_before)])
  )
  original_data <- original_data[order(original_data$branch_length), ]

  members <- stats::setNames(as.list(tree$tip.label), tree$tip.label)
  n_before <- length(tree$tip.label)
  cli::cli_progress_bar("Merging tips", total = NA)
  repeat {
    cherries <- .short_cherries(tree, threshold)
    if (length(cherries) == 0) {
      break
    }
    for (pair in cherries) {
      members[[pair$kept]] <- c(members[[pair$kept]], members[[pair$dropped]])
    }
    members[purrr::map_chr(cherries, "dropped")] <- NULL
    tree <- ape::drop.tip(tree, purrr::map_chr(cherries, "dropped"))
    cli::cli_progress_update()
  }
  cli::cli_progress_done()

  if (length(tree$tip.label) < 3) {
    cli::cli_abort(c(
      "Only {length(tree$tip.label)} tip{?s} {cli::qty(length(tree$tip.label))}{?is/are} left after the merges.",
      "i" = "The model needs 3 or more tips. Use a smaller {.arg threshold}."
    ))
  }

  tree <- ape::reorder.phylo(tree, "cladewise")
  merged_data <- tibble::tibble(
    species = tree$tip.label,
    trait = purrr::map_dbl(tree$tip.label, \(x) mean(traits[members[[x]]])),
    anc_node = unname(.tip_parents(tree))
  )
  lengths_after <- .tip_lengths(tree)
  groups <- purrr::keep(members[tree$tip.label], \(x) length(x) > 1)
  if (print) {
    .report_merge(
      groups = groups,
      threshold = threshold,
      n_before = n_before,
      lengths_before = lengths_before,
      lengths_after = lengths_after
    )
  }
  invisible(list(
    original_data = original_data,
    merged_data = merged_data,
    pruned_tree = tree
  ))
}

# Internals --------------------------------------------------------------

#' Show the changes that merge_tips() made
#'
#' @param groups A named list. For each merged tip, the names of the original
#'   species in it.
#' @param threshold A number. The threshold of the terminal branches.
#' @param n_before A whole number. The number of species before the merges.
#' @param lengths_before,lengths_after Named numeric vectors with the lengths
#'   of the terminal branches before and after the merges.
#' @return `NULL`, invisibly.
#' @noRd
.report_merge <- function(
  groups,
  threshold,
  n_before,
  lengths_before,
  lengths_after
) {
  n_after <- length(lengths_after)
  short_before <- names(lengths_before)[lengths_before < threshold]
  short_after <- names(lengths_after)[lengths_after < threshold]
  limit <- stringr::str_trim(.format_number(threshold))
  if (length(groups) == 0) {
    cli::cli_alert_success(
      "No two sister species have terminal branches shorter than {limit}. The data and the tree did not change."
    )
    if (length(short_after) > 0) {
      cli::cli_alert_info(
        "{length(short_after)} terminal branch{?es} {?is/are} shorter than {limit}, but {?its/their} sister is a long branch or a clade: {.val {short_after}}."
      )
    }
    return(invisible())
  }
  cli::cli_rule(left = "Merged tips")
  cli::cli_alert_warning(
    "{length(short_before)} terminal branch{?es} {?was/were} shorter than {limit}."
  )
  cli::cli_alert_success(
    "Merged {n_before - n_after + length(groups)} species into {length(groups)} tip{?s}:"
  )
  details <- purrr::imap_chr(groups, \(species, kept) {
    cli::format_inline(
      "{.val {kept}}: the mean of {length(species)} species ({.val {species}})."
    )
  })
  cli::cli_bullets(stats::setNames(details, rep(" ", length(details))))
  shortest <- stringr::str_trim(.format_number(min(lengths_after)))
  cli::cli_alert_info(
    "{n_after} tip{?s} remain. The shortest terminal branch is now {shortest}."
  )
  if (length(short_after) > 0) {
    cli::cli_alert_info(
      "{length(short_after)} terminal branch{?es} {?is/are} still shorter than {limit}, because {?its/their} sister is a long branch or a clade: {.val {short_after}}."
    )
  }
  cli::cli_alert_success("Use the returned data and tree in {.fn fit_fabric}:")
  cli::cli_code(c(
    "merged <- merge_tips(tree, data, threshold)",
    "fit_fabric(merged$pruned_tree, merged$merged_data, ...)"
  ))
  invisible()
}

#' Find the pairs of sister species with two short terminal branches
#'
#' @param tree An `ape::phylo` tree.
#' @param threshold A number. The threshold of the terminal branches.
#' @return A list with one element for each pair: `kept`, the first species in
#'   alphabetical order (C locale), and `dropped`, the other species. The list
#'   is empty if no pair has two branches that are shorter than `threshold`.
#' @noRd
.short_cherries <- function(tree, threshold) {
  is_tip <- tree$edge[, 2] <= length(tree$tip.label)
  parent <- tree$edge[is_tip, 1]
  child <- tree$edge[is_tip, 2]
  short <- tree$edge.length[is_tip] < threshold
  pairs <- split(seq_along(parent), parent)
  pairs <- purrr::keep(pairs, \(i) length(i) == 2 && all(short[i]))
  unname(purrr::map(pairs, \(i) {
    species <- sort(tree$tip.label[child[i]], method = "radix")
    list(kept = species[[1]], dropped = species[[2]])
  }))
}

#' Get the lengths of the terminal branches
#'
#' @param tree An `ape::phylo` tree.
#' @return A named numeric vector with one length for each tip. The names are
#'   the tip labels.
#' @noRd
.tip_lengths <- function(tree) {
  tips <- seq_along(tree$tip.label)
  stats::setNames(
    tree$edge.length[match(tips, tree$edge[, 2])],
    tree$tip.label
  )
}

#' Get the ancestor node of each tip
#'
#' @param tree An `ape::phylo` tree.
#' @return A named integer vector with one node index for each tip. The names
#'   are the tip labels.
#' @noRd
.tip_parents <- function(tree) {
  tips <- seq_along(tree$tip.label)
  stats::setNames(
    as.integer(tree$edge[match(tips, tree$edge[, 2]), 1]),
    tree$tip.label
  )
}
