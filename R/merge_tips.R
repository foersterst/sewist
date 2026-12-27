#' Remove sister species that have very short terminal branches
#'
#' @description
#' `merge_tips()` removes the species that have a very short terminal branch.
#' With the default `method = "drop_short"`, it removes every species whose
#' terminal branch is shorter than `threshold`. This is the procedure of the
#' BayesTraits manual.
#'
#' The other methods keep more of the data. They find pairs of sister species
#' in which both terminal branches are shorter than `threshold`, and for each
#' pair they keep one tip or no tip, as `method` tells them. They repeat this
#' until no pair of sister species has two branches that are shorter than
#' `threshold`. A short branch whose sister is a long branch or a clade stays
#' in the tree.
#'
#' Use the function if the Fabric models have problems with very short
#' terminal branches in your tree.
#'
#' @param tree A rooted, fully bifurcating `ape::phylo` tree with branch
#'   lengths.
#' @param data A data frame. The first column contains the species names. The
#'   second column contains the trait. The species must be the same as the
#'   tips of `tree`. Use [check_data()] first.
#' @param threshold A number that is more than 0. The function uses a pair of
#'   sister species if both terminal branches are shorter than this number.
#'   Give it in the units of the branch lengths of `tree`.
#' @param method A string. What the function removes:
#'   * `"drop_short"`: Every species whose terminal branch is shorter than
#'     `threshold`. This method does not use pairs.
#'
#'   The other methods use pairs of sister species. For each pair:
#'   * `"drop_avg"`: Keep one tip and give it the mean of the values of the
#'     species in it.
#'   * `"drop_x0"`: Keep the species whose value is nearest to `x0`, the root
#'     value of the Brownian motion fit. Remove the other species.
#'   * `"drop_tip"`: Keep one species of the pair at random. Remove the other
#'     species.
#'   * `"drop_cherry"`: Remove both species of the pair.
#' @param print `TRUE` or `FALSE`. If `TRUE`, the function shows a summary of
#'   the changes in the console.
#'
#' @details
#' The BayesTraits manual says that very short terminal branches can cause
#' problems in the Fabric models, but it does not give a threshold. Look at
#' the `branch_length` column of `original_data` to select one.
#'
#' The four pair methods use a pair only if both terminal branches are shorter
#' than `threshold`. Thus, they do not touch a species with a long branch. A
#' short branch whose sister is a long branch or a clade stays in the tree,
#' and the summary shows these branches. `"drop_short"` does not keep any
#' short terminal branch.
#'
#' The BayesTraits manual says that a very short terminal branch can make the
#' variance of the model too large, because a change on a short branch is a
#' fast change. It tells you to remove the species with these branches, which
#' is what `"drop_short"` does.
#'
#' # The methods
#'
#' `"drop_short"` removes every species with a short terminal branch, and thus
#' it can remove a species whose sister has a long branch. It is the method of
#' the BayesTraits manual, and the only method that leaves no terminal branch
#' shorter than `threshold`. It does not change the values that stay. It is
#' the default, because a short terminal branch that stays can make the
#' variance of the model too large.
#'
#' `"drop_avg"` keeps all the data, but it makes the variance of the trait
#' smaller, because a mean varies less than the values that make it.
#'
#' `"drop_x0"` removes the species of each pair that is further from the root
#' value `x0` of [geiger::fitContinuous()]. The function fits Brownian motion
#' one time, on the tree and the data that you give it, before it removes
#' anything. This method removes the more extreme species of each pair. Thus,
#' it can also remove the large changes that the Fabric models look for. Use
#' it only if you think that the extreme value is an error.
#'
#' `"drop_tip"` keeps one species at random. Use [set.seed()] before the
#' function for the same result each time. This method does not move the
#' values towards the mean, but a different seed gives a different data set.
#'
#' `"drop_cherry"` removes both species. Of the pair methods, this one removes
#' the most data, but it does not change the values that stay.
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
#'     `anc_node`, one row for each tip that stays. The rows are in the order
#'     of the tips of `pruned_tree`. With `method = "drop_avg"`, `trait` is
#'     the mean of the species in the tip. With the other methods, it is the
#'     value of the species that stays.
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
merge_tips <- function(
  tree,
  data,
  threshold,
  method = c("drop_short", "drop_avg", "drop_x0", "drop_tip", "drop_cherry"),
  print = TRUE
) {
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
  method <- rlang::arg_match(method)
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

  x0 <- NA_real_
  if (method == "drop_x0") {
    cli::cli_progress_step("Fitting Brownian motion with {.fn geiger::fitContinuous}")
    x0 <- .fit_bm(tree, data)$root
    cli::cli_progress_done()
  }

  members <- stats::setNames(as.list(tree$tip.label), tree$tip.label)
  n_before <- length(tree$tip.label)
  records <- list()
  label <- if (method == "drop_avg") "Merging tips" else "Removing tips"
  cli::cli_progress_bar(label, total = NA)
  repeat {
    if (method == "drop_short") {
      short <- .tip_lengths(tree)
      short <- sort(names(short)[short < threshold], method = "radix")
      pairs <- if (length(short) == 0) {
        list()
      } else {
        list(list(kept = NA_character_, dropped = short))
      }
    } else {
      cherries <- .short_cherries(tree, threshold)
      pairs <- purrr::map(cherries, \(x) .pick_tips(x, method, traits, x0))
    }
    if (length(pairs) == 0) {
      break
    }
    dropped <- unlist(purrr::map(pairs, "dropped"))
    left <- length(tree$tip.label) - length(dropped)
    if (left < 3) {
      cli::cli_abort(c(
        "Only {left} tip{?s} {cli::qty(left)}{?is/are} left.",
        "i" = "The model needs 3 or more tips. Use a smaller {.arg threshold}."
      ))
    }
    for (pair in pairs) {
      if (method == "drop_avg") {
        members[[pair$kept]] <- c(
          members[[pair$kept]],
          unlist(members[pair$dropped], use.names = FALSE)
        )
      }
      members[pair$dropped] <- NULL
    }
    records <- c(records, pairs)
    tree <- ape::drop.tip(tree, dropped)
    cli::cli_progress_update()
  }
  cli::cli_progress_done()

  if (length(tree$tip.label) < 3) {
    cli::cli_abort(c(
      "Only {length(tree$tip.label)} tip{?s} {cli::qty(length(tree$tip.label))}{?is/are} left.",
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
  if (print) {
    .report_merge(
      records = records,
      method = method,
      x0 = x0,
      groups = purrr::keep(members[tree$tip.label], \(x) length(x) > 1),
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

#' Choose which species of a pair stays
#'
#' @param species A character vector with the names of the two species, in
#'   alphabetical order (C locale).
#' @param method A string: `"drop_short"`, `"drop_avg"`, `"drop_x0"`,
#'   `"drop_tip"` or `"drop_cherry"`.
#' @param traits A named numeric vector with the value of each species.
#' @param x0 A number. The root value of the Brownian motion fit, for
#'   `"drop_x0"`. It is `NA` for the other methods.
#' @return A list with the elements `kept` (the name of the species that
#'   stays, or `NA` for `"drop_cherry"`) and `dropped` (the names of the
#'   species that go).
#' @noRd
.pick_tips <- function(species, method, traits, x0) {
  if (method == "drop_cherry") {
    return(list(kept = NA_character_, dropped = species))
  }
  if (method == "drop_x0") {
    keep <- which.min(abs(traits[species] - x0))
  } else if (method == "drop_tip") {
    keep <- sample.int(2, 1)
  } else {
    keep <- 1
  }
  list(kept = species[[keep]], dropped = species[-keep])
}

#' Show the changes that merge_tips() made
#'
#' @param records A list with one element for each pair that the function
#'   used: `kept` and `dropped`. For `"drop_short"` there is one element for
#'   each pass, with `kept` set to `NA`.
#' @param method A string. The method of `merge_tips()`.
#' @param x0 A number. The root value of the Brownian motion fit, or `NA`.
#' @param groups A named list. For `"drop_avg"`, the names of the original
#'   species in each tip that holds more than one species.
#' @param threshold A number. The threshold of the terminal branches.
#' @param n_before A whole number. The number of species before the changes.
#' @param lengths_before,lengths_after Named numeric vectors with the lengths
#'   of the terminal branches before and after the changes.
#' @return `NULL`, invisibly.
#' @noRd
.report_merge <- function(
  records,
  method,
  x0,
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
  stayed <- function() {
    if (length(short_after) == 0) {
      return(invisible())
    }
    cli::cli_alert_info(
      "{length(short_after)} terminal branch{?es} {?is/are} still shorter than {limit}, because {?its/their} sister is a long branch or a clade: {.val {short_after}}."
    )
  }
  if (length(records) == 0) {
    if (method == "drop_short") {
      cli::cli_alert_success(
        "No terminal branch is shorter than {limit}. The data and the tree did not change."
      )
    } else {
      cli::cli_alert_success(
        "No two sister species have terminal branches shorter than {limit}. The data and the tree did not change."
      )
    }
    stayed()
    return(invisible())
  }
  cli::cli_rule(left = "Short terminal branches")
  cli::cli_alert_warning(
    "{length(short_before)} terminal branch{?es} {?was/were} shorter than {limit}."
  )
  if (method == "drop_avg") {
    cli::cli_alert_success(
      "Merged {n_before - n_after + length(groups)} species into {length(groups)} tip{?s}:"
    )
    details <- purrr::imap_chr(groups, \(species, kept) {
      cli::format_inline(
        "{.val {kept}}: the mean of {length(species)} species ({.val {species}})."
      )
    })
  } else {
    reason <- switch(method,
      drop_x0 = cli::format_inline(
        ", the species of each pair that is further from x0 = {stringr::str_trim(.format_number(x0))}"
      ),
      drop_tip = ", one species of each pair at random",
      drop_cherry = ", both species of each pair",
      drop_short = ", every species with a terminal branch shorter than the threshold"
    )
    cli::cli_alert_success("Removed {n_before - n_after} species{reason}:")
    details <- purrr::map_chr(records, \(pair) {
      if (is.na(pair$kept)) {
        cli::format_inline("Removed {.val {pair$dropped}}.")
      } else {
        cli::format_inline(
          "Kept {.val {pair$kept}}, removed {.val {pair$dropped}}."
        )
      }
    })
  }
  cli::cli_bullets(stats::setNames(details, rep(" ", length(details))))
  shortest <- stringr::str_trim(.format_number(min(lengths_after)))
  cli::cli_alert_info(
    "{n_after} tip{?s} remain. The shortest terminal branch is now {shortest}."
  )
  stayed()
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
#' @return A list with one character vector for each pair: the names of the
#'   two species, in alphabetical order (C locale). The list is empty if no
#'   pair has two branches that are shorter than `threshold`.
#' @noRd
.short_cherries <- function(tree, threshold) {
  is_tip <- tree$edge[, 2] <= length(tree$tip.label)
  parent <- tree$edge[is_tip, 1]
  child <- tree$edge[is_tip, 2]
  short <- tree$edge.length[is_tip] < threshold
  pairs <- split(seq_along(parent), parent)
  pairs <- purrr::keep(pairs, \(i) length(i) == 2 && all(short[i]))
  unname(purrr::map(pairs, \(i) {
    sort(tree$tip.label[child[i]], method = "radix")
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
