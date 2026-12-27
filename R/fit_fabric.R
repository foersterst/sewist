#' Fit a model of the Fabric family in BayesTraits
#'
#' @description
#' `fit_fabric()` writes the BayesTraits V5 input files for one model of the
#' Fabric family. Then it runs one or more MCMC chains in parallel. The model
#' depends on `betas`, `scalars` and `trend`:
#'
#' | Model             | `betas` | `scalars` | `trend` |
#' |-------------------|---------|-----------|---------|
#' | `Brownian motion` | `FALSE` | `FALSE`   | `FALSE` |
#' | `Betas only`      | `TRUE`  | `FALSE`   | `FALSE` |
#' | `Scalars only`    | `FALSE` | `TRUE`    | `FALSE` |
#' | `Fabric`          | `TRUE`  | `TRUE`    | `FALSE` |
#' | `Fabric + trend`  | `TRUE`  | `TRUE`    | `TRUE`  |
#' | `Scalars + trend` | `FALSE` | `TRUE`    | `TRUE`  |
#'
#' The function does not do a check of convergence and does not post-process
#' the output. Use the paths in the result for these steps.
#'
#' @param tree A rooted, fully bifurcating `ape::phylo` tree with branch
#'   lengths.
#' @param data A data frame. The first column contains the species names. These
#'   names must be the same as the tip labels of `tree`. The second column
#'   contains the trait.
#' @param betas,scalars,trend `TRUE` or `FALSE`. Use directional changes
#'   (betas), changes in evolvability (rate scalars) and a global trend. If all
#'   three are `FALSE`, the function fits Brownian motion.
#' @param priors A named list of BayesTraits prior strings, with the elements
#'   `beta`, `scalar` and `trend`. For example,
#'   `list(beta = "weibull 0.25 1.5", trend = "normal 0 0.0018")`. You must
#'   give `beta` when `betas = TRUE`. The default of `scalar` is
#'   `"gamma 1.2 5.0"`. The default of `trend` is `"normal 0 1"`. These are the
#'   BayesTraits defaults.
#' @param beta_cost A number. The cost, in log units, of one beta at the
#'   highest point of the beta prior. The BayesTraits manual recommends a cost
#'   of 2 or more. The function changes the cost into the BayesTraits
#'   threshold, `-beta_cost - log(max density)`, and writes it in the
#'   `RJThreshold FabricBeta` command. The threshold makes the cost of a beta
#'   exactly `beta_cost` at the most probable value of the prior, and more for
#'   all the other values. The `Fabric` command of BayesTraits uses a flat
#'   threshold of -2 in place of this calculation, so a sewist run is not the
#'   same as a BayesTraits run with the same number. This works for gamma,
#'   Weibull, lognormal, uniform and exponential priors. The function uses
#'   `beta_cost` only when `betas = TRUE`.
#' @param scalar_cost `NULL`, or a number. The cost, in log units, of one
#'   scalar at the highest point of the scalar prior, in the same way as
#'   `beta_cost`. If `NULL`, the function writes no `RJThreshold Node`
#'   command, so BayesTraits uses a threshold of 0 and the cost of a scalar is
#'   `-log(max density)` of the scalar prior, which is 2.05 for the default
#'   `"gamma 1.2 5.0"`. Give `scalar_cost = beta_cost` to make a beta and a
#'   scalar equally costly, as Pagel et al. (2022) did. The function uses
#'   `scalar_cost` only when `scalars = TRUE`.
#' @param n_chains A whole number. The number of independent MCMC chains.
#' @param ncores A whole number. The number of chains to run at the same time.
#' @param iterations A whole number. The number of MCMC iterations after the
#'   burn-in. BayesTraits counts the burn-in in its `Iterations` command, so the
#'   function gives `iterations + burnin` to that command.
#' @param burnin A whole number. The number of burn-in iterations.
#' @param sample A whole number. The sampling frequency.
#' @param stones `NULL` for no stepping-stone sampler. Otherwise, a numeric
#'   vector of length 2: the number of stones and the number of iterations for
#'   each stone.
#' @param lock_model `TRUE` or `FALSE`. If `TRUE`, the stepping-stone sampler
#'   uses the model of the last sample of the chain (the number and positions
#'   of the betas and scalars). This is the BayesTraits `RJLockModel` command.
#'   The BayesTraits manual recommends it, with 10 to 20 chains to show the
#'   range of the log marginal likelihoods. The function uses `lock_model` only
#'   with `stones` and with betas or scalars.
#' @param seed `NULL`, or one seed for each chain. If `NULL`, the function gets
#'   the seeds from the R random number generator. The seeds are in the input
#'   files.
#' @param save_trees `TRUE` or `FALSE`. If `TRUE`, BayesTraits saves the tree
#'   of each sample (the `Output.trees` file).
#' @param prefix A string. The prefix of the output files. Use only letters,
#'   digits, `_`, `.` and `-`.
#' @param dir A string. The folder for the output files. The default is the
#'   temporary folder of the R session. R deletes that folder when the session
#'   stops.
#' @param rundir `TRUE` or `FALSE`. The layout of the output files. See the
#'   section "Output files".
#' @param overwrite `TRUE` or `FALSE`. If `TRUE`, the function replaces the
#'   output files that exist. If `FALSE`, the function stops with an error if
#'   the output files exist.
#' @param append `TRUE` or `FALSE`. If `TRUE`, the function adds `n_chains`
#'   new chains to the chains that exist in `dir` with the same `prefix` and
#'   `rundir`. See the section "Add chains".
#' @param run `TRUE` or `FALSE`. If `FALSE`, the function does not run
#'   BayesTraits. It only finds the output files of an earlier run with the
#'   same arguments. Set `n_chains` to the total number of chains.
#'
#' @section Output files:
#' If `rundir = TRUE`, each chain has its own folder in `dir`: `run01`,
#' `run02`, and so on. The names of the files start with `prefix`. For
#' example, `run01/<prefix>-Log.txt` and `run01/<prefix>-VarRates.txt`.
#'
#' If `rundir = FALSE`, all the files are in `dir`. The names of the files
#' start with a tag for the chain and then `prefix`. For example,
#' `r01-<prefix>-Log.txt` and `r01-<prefix>-VarRates.txt`.
#'
#' Each chain has these files:
#'
#' * `infile`: The commands for BayesTraits.
#' * `stdout`: The screen output of BayesTraits.
#' * `Log`: The MCMC samples.
#' * `Schedule`: The acceptance rates of the MCMC proposals.
#' * `VarRates`: The betas and scalars. Not for Brownian motion.
#' * `Stones`: The stepping-stone sampler. Only with `stones`.
#' * `Output`: The trees that BayesTraits writes. BayesTraits writes this file
#'   with `save_trees = TRUE`, and also for some models, for example Fabric.
#'
#' The function also writes one data file (`<prefix>-data.txt`) and one tree
#' file (`<prefix>-tree.nex`) for all the chains. If `rundir = TRUE`, these
#' files are in `run01`. If `rundir = FALSE`, they are in `dir`.
#'
#' @section Add chains:
#' Use `append = TRUE` to add chains to a model that you fitted before, for
#' example when the chains did not converge. Use the same arguments as in the
#' first run, but set `n_chains` to the number of new chains. The new chains
#' get the next numbers. For example, if `run01` and `run02` exist, the new
#' chains are `run03`, `run04`, and so on.
#'
#' Before it runs BayesTraits, the function makes sure that:
#'
#' * The settings in the new input files are the same as in the input file of
#'   the first chain. The function ignores the `Seed` and `LogFile` lines.
#' * `data` and `tree` are the same as the data file and the tree file of the
#'   first run.
#' * The new seeds are different from the seeds of the existing chains.
#'
#' The new chains use the data file and the tree file of the first run. The
#' result contains all the chains.
#'
#' @return A tibble with one row for each file of each chain. The data file
#'   and the tree file have one row for each chain too. The tibble has these
#'   columns:
#'   * `model`: The name of the model. See the table in the description.
#'   * `chain`: The number of the chain.
#'   * `file`: The type of file: `"data"`, `"tree"`, `"infile"`, `"Log"`,
#'     `"VarRates"`, `"Stones"`, `"Schedule"`, `"Output"` or `"stdout"`.
#'   * `path`: The full path of the file.
#'
#' @seealso [check_software()] to find BayesTraits.
#'
#' @export
#' @examples
#' \dontrun{
#' fit <- fit_fabric(
#'   tree = tree,
#'   data = dd,
#'   priors = list(beta = "gamma 4.08 0.0703", trend = "normal 0 0.0018"),
#'   beta_cost = 2,
#'   n_chains = 6,
#'   iterations = 10000000,
#'   burnin = 2000000,
#'   sample = 10000,
#'   stones = c(100, 10000),
#'   lock_model = TRUE,
#'   prefix = "fabric",
#'   dir = "bt/fabric"
#' )
#' fit[fit$file == "VarRates", ]
#' }
fit_fabric <- function(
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
) {
  .check_flag(betas)
  .check_flag(scalars)
  .check_flag(trend)
  .check_flag(lock_model)
  .check_flag(save_trees)
  .check_flag(rundir)
  .check_flag(overwrite)
  .check_flag(append)
  .check_flag(run)
  if (append && overwrite) {
    cli::cli_abort(
      "Set {.arg append} or {.arg overwrite} to {.code TRUE}, not both."
    )
  }
  if (append && !run) {
    cli::cli_abort(c(
      "{.code append = TRUE} needs {.code run = TRUE}.",
      "i" = "To find the files of all the chains, use {.code run = FALSE} with the total number of chains in {.arg n_chains}."
    ))
  }
  model <- .fabric_model(betas, scalars, trend)
  if (
    !is.numeric(beta_cost) ||
      length(beta_cost) != 1 ||
      is.na(beta_cost) ||
      beta_cost < 0
  ) {
    cli::cli_abort("{.arg beta_cost} must be one number of 0 or more.")
  }
  if (
    !is.null(scalar_cost) &&
      (!is.numeric(scalar_cost) ||
        length(scalar_cost) != 1 ||
        is.na(scalar_cost) ||
        scalar_cost < 0)
  ) {
    cli::cli_abort(
      "{.arg scalar_cost} must be {.code NULL} or one number of 0 or more."
    )
  }
  .check_whole(n_chains, min = 1)
  .check_whole(ncores, min = 1)
  .check_whole(iterations, min = 1)
  .check_whole(burnin, min = 0)
  .check_whole(sample, min = 1)
  if (!is.null(stones)) {
    if (
      !is.numeric(stones) ||
        length(stones) != 2 ||
        any(stones < 1) ||
        any(stones != round(stones))
    ) {
      cli::cli_abort(c(
        "{.arg stones} must be {.code NULL} or two positive whole numbers.",
        "i" = "For example, {.code c(1000, 50000)} gives 1000 stones of 50000 iterations."
      ))
    }
  }
  if (
    !rlang::is_string(prefix) ||
      !stringr::str_detect(prefix, "^[A-Za-z0-9_.-]+$")
  ) {
    cli::cli_abort(
      "{.arg prefix} must be one string of letters, digits, {.code _}, {.code .} or {.code -}."
    )
  }
  if (!rlang::is_string(dir) || !nzchar(dir)) {
    cli::cli_abort(
      "{.arg dir} must be a single string, not {.obj_type_friendly {dir}}."
    )
  }

  tree <- .check_tree(tree)
  data <- .validate_data(data, tree)
  priors <- .check_priors(priors, betas = betas, scalars = scalars, trend = trend)
  beta_threshold <- NA_real_
  if (betas) {
    beta_threshold <- .rj_threshold(priors$beta, beta_cost, "beta")
    cli::cli_inform(c(
      "i" = "Using {.code RJThreshold FabricBeta {signif(beta_threshold, 7)}} (a cost of {beta_cost} at the highest point of the beta prior)."
    ))
  }
  scalar_threshold <- NA_real_
  if (scalars && !is.null(scalar_cost)) {
    scalar_threshold <- .rj_threshold(priors$scalar, scalar_cost, "scalar")
    cli::cli_inform(c(
      "i" = "Using {.code RJThreshold Node {signif(scalar_threshold, 7)}} (a cost of {scalar_cost} at the highest point of the scalar prior)."
    ))
  }
  if (lock_model && (is.null(stones) || (!betas && !scalars))) {
    cli::cli_inform(
      "Ignoring {.code lock_model = TRUE}: it needs {.arg stones} and betas or scalars."
    )
    lock_model <- FALSE
  }

  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  dir <- normalizePath(dir, winslash = "/")
  first <- 1
  if (append) {
    n_old <- .count_chains(dir, prefix, rundir)
    if (n_old == 0) {
      cli::cli_abort(c(
        "Can't find chains with the prefix {.val {prefix}} in {.path {dir}}.",
        "i" = "Make sure that {.arg prefix}, {.arg dir} and {.arg rundir} are the same as in the first run."
      ))
    }
    first <- n_old + 1
  }
  layout_all <- .run_layout(dir, prefix, seq_len(first + n_chains - 1), rundir)
  layout <- layout_all[seq(first, nrow(layout_all)), ]

  old_seeds <- .read_seeds(layout_all$infile[seq_len(first - 1)])
  if (run && is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, n_chains)
    while (any(dup <- seed %in% old_seeds)) {
      seed[dup] <- sample.int(.Machine$integer.max, sum(dup))
    }
  }
  if (!is.null(seed)) {
    .check_whole(seed, min = 1)
    if (length(seed) != n_chains) {
      cli::cli_abort(
        "{.arg seed} must have one value for each chain ({n_chains}), not {length(seed)}."
      )
    }
    if (any(seed %in% old_seeds)) {
      cli::cli_abort(c(
        "{.arg seed} must be different from the seeds of the existing chains.",
        "x" = "Seeds that exist already: {.val {intersect(seed, old_seeds)}}."
      ))
    }
  }

  if (append) {
    cli::cli_inform(c(
      "v" = "Adding chains {first} to {nrow(layout_all)} to the {.val {model}} model."
    ))
  } else {
    cli::cli_inform(c("i" = "Fitting the {.val {model}} model."))
  }

  if (run) {
    bt_path <- .find_program("BayesTraitsV5")
    infiles <- purrr::map(seq_len(n_chains), \(i) {
      .make_infile(
        betas = betas,
        scalars = scalars,
        trend = trend,
        priors = priors,
        beta_threshold = beta_threshold,
        scalar_threshold = scalar_threshold,
        iterations = iterations + burnin,
        burnin = burnin,
        sample = sample,
        stones = stones,
        lock_model = lock_model,
        seed = seed[[i]],
        save_trees = save_trees,
        logfile = layout$base[[i]]
      )
    })
    if (append) {
      .check_append(layout_all, first, infiles[[1]], tree, data)
    }
    .clear_outputs(layout, overwrite, shared = !append)
    for (wd in unique(layout$wd)) {
      dir.create(wd, showWarnings = FALSE, recursive = TRUE)
    }
    if (!append) {
      ape::write.nexus(tree, file = layout$tree[[1]], translate = TRUE)
      utils::write.table(
        data,
        file = layout$data[[1]],
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        col.names = FALSE
      )
    }
    for (i in seq_len(n_chains)) {
      writeLines(infiles[[i]], layout$infile[[i]])
    }
    total_its <- iterations + burnin + if (is.null(stones)) 0 else prod(stones)
    .run_chains(bt_path, layout, ncores, total_its)
    .rename_outputs(layout)
  }

  outputs <- .list_outputs(layout_all, model)
  .check_outputs(
    outputs,
    nrow(layout_all),
    stones = !is.null(stones),
    varrates = model != "Brownian motion",
    dir = dir
  )
  outputs
}

# Internals --------------------------------------------------------------

#' Check that new chains can join the existing chains
#'
#' @param layout_all The tibble that `.run_layout()` makes for all chains.
#' @param first A whole number. The number of the first new chain.
#' @param infile A character vector. The input file of the first new chain.
#' @param tree The checked `ape::phylo` tree.
#' @param data The checked data frame.
#' @param call The environment of the function that the error message shows.
#' @return `NULL`, invisibly.
#' @noRd
.check_append <- function(
  layout_all,
  first,
  infile,
  tree,
  data,
  call = rlang::caller_env()
) {
  old_files <- layout_all$infile[seq_len(first - 1)]
  old_file <- old_files[file.exists(old_files)][1]
  strip <- \(x) x[!stringr::str_detect(x, "^(Seed|LogFile) ")]
  old_lines <- strip(readLines(old_file))
  new_lines <- strip(infile)
  if (!identical(old_lines, new_lines)) {
    cli::cli_abort(
      c(
        "The model settings are different from the settings of the existing chains.",
        "x" = "Existing: {.code {setdiff(old_lines, new_lines)}}.",
        "x" = "New: {.code {setdiff(new_lines, old_lines)}}.",
        "i" = "Use the same arguments as in the first run."
      ),
      call = call
    )
  }
  old_tree <- ape::read.nexus(layout_all$tree[[1]])
  if (!isTRUE(ape::all.equal.phylo(tree, old_tree))) {
    cli::cli_abort(
      c(
        "{.arg tree} is different from the tree of the existing chains.",
        "i" = "The existing chains use {.file {layout_all$tree[[1]]}}."
      ),
      call = call
    )
  }
  old_data <- utils::read.table(
    layout_all$data[[1]],
    sep = "\t",
    quote = "",
    comment.char = "",
    col.names = c("species", "trait"),
    colClasses = c("character", "numeric")
  )
  old_data <- old_data[order(old_data$species), ]
  new_data <- data[order(data$species), ]
  same_data <- identical(old_data$species, new_data$species) &&
    isTRUE(all.equal(old_data$trait, new_data$trait, check.attributes = FALSE))
  if (!same_data) {
    cli::cli_abort(
      c(
        "{.arg data} is different from the data of the existing chains.",
        "i" = "The existing chains use {.file {layout_all$data[[1]]}}."
      ),
      call = call
    )
  }
  invisible()
}

#' Check that the important output files exist
#'
#' @param outputs The tibble that `.list_outputs()` makes.
#' @param n_chains A whole number. The number of chains.
#' @param stones `TRUE` if the chains used the stepping-stone sampler.
#' @param varrates `TRUE` if the model writes a `VarRates` file.
#' @param dir A string. The output folder, for the error message.
#' @param call The environment of the function that the error message shows.
#' @return `NULL`, invisibly.
#' @noRd
.check_outputs <- function(
  outputs,
  n_chains,
  stones,
  varrates,
  dir,
  call = rlang::caller_env()
) {
  needed <- c("Log", if (varrates) "VarRates", if (stones) "Stones")
  expected <- expand.grid(
    chain = seq_len(n_chains),
    file = needed,
    stringsAsFactors = FALSE
  )
  found <- paste(outputs$chain, outputs$file)
  missing <- expected[!paste(expected$chain, expected$file) %in% found, ]
  if (nrow(missing) > 0) {
    labels <- paste0("chain ", missing$chain, ": ", missing$file)
    cli::cli_abort(
      c(
        "Can't find {nrow(missing)} output file{?s} in {.path {dir}}.",
        "x" = "Missing: {utils::head(labels, 5)}.",
        "i" = "Read the {.file stdout} file of the chain to see the BayesTraits messages."
      ),
      call = call
    )
  }
  invisible()
}

#' Check the priors
#'
#' @param priors The named list of prior strings that the user gave.
#' @param betas,scalars,trend `TRUE` or `FALSE`. The parts of the model.
#' @param call The environment of the function that the error message shows.
#' @return A named list with one normalized prior string for each part of the
#'   model.
#' @noRd
.check_priors <- function(
  priors,
  betas,
  scalars,
  trend,
  call = rlang::caller_env()
) {
  n_params <- c(
    weibull = 2,
    gamma = 2,
    uniform = 2,
    exp = 1,
    normal = 2,
    lognormal = 2,
    chi = 1,
    sgamma = 2,
    beta = 2,
    invgamma = 2
  )
  if (!is.list(priors) || (length(priors) > 0 && is.null(names(priors)))) {
    cli::cli_abort("{.arg priors} must be a named list.", call = call)
  }
  unknown <- setdiff(names(priors), c("beta", "scalar", "trend"))
  if (length(unknown) > 0) {
    cli::cli_abort(
      c(
        "{.arg priors} has unknown element{?s}: {.val {unknown}}.",
        "i" = "Use {.val beta}, {.val scalar} or {.val trend}."
      ),
      call = call
    )
  }
  used <- c(beta = betas, scalar = scalars, trend = trend)
  ignored <- intersect(names(priors), names(used)[!used])
  if (length(ignored) > 0) {
    cli::cli_inform(
      "Ignoring the prior{?s} for {.val {ignored}}: not in this model."
    )
  }
  if (betas && is.null(priors$beta)) {
    cli::cli_abort(
      c(
        "You must give a prior for the betas when {.code betas = TRUE}.",
        "i" = "For example, {.code priors = list(beta = \"weibull 0.25 1.5\")}."
      ),
      call = call
    )
  }
  if (scalars && is.null(priors$scalar)) {
    priors$scalar <- "gamma 1.2 5.0"
  }
  if (trend && is.null(priors$trend)) {
    priors$trend <- "normal 0 1"
    cli::cli_inform(c(
      "i" = "Using the BayesTraits default prior for the trend, {.val normal 0 1}.",
      "i" = "Use {.fn tune_priors} to find a trend prior that fits the scale of your data."
    ))
  }
  for (nm in names(used)[used]) {
    p <- stringr::str_split_1(stringr::str_trim(priors[[nm]]), "\\s+")
    dist <- stringr::str_to_lower(p[[1]])
    values <- suppressWarnings(as.numeric(p[-1]))
    if (!dist %in% names(n_params)) {
      cli::cli_abort(
        c(
          "The {nm} prior has an unknown distribution: {.val {p[[1]]}}.",
          "i" = "Use one of {.val {names(n_params)}}."
        ),
        call = call
      )
    }
    if (length(values) != n_params[[dist]] || anyNA(values)) {
      cli::cli_abort(
        "The {nm} prior {.val {priors[[nm]]}} must have {n_params[[dist]]} numeric parameter{?s}.",
        call = call
      )
    }
    priors[[nm]] <- paste(c(dist, p[-1]), collapse = " ")
  }
  priors[intersect(names(priors), names(used)[used])]
}

#' Remove the output files of an earlier run
#'
#' @param layout The tibble that `.run_layout()` makes.
#' @param overwrite `TRUE` or `FALSE`. If `FALSE`, the function stops with an
#'   error if output files exist.
#' @param shared `TRUE` or `FALSE`. If `TRUE`, the function also removes the
#'   data file and the tree file.
#' @param call The environment of the function that the error message shows.
#' @return `NULL`, invisibly.
#' @noRd
.clear_outputs <- function(
  layout,
  overwrite,
  shared = TRUE,
  call = rlang::caller_env()
) {
  data_tree <- c(layout$data[[1]], layout$tree[[1]])
  existing <- c(
    if (shared) data_tree,
    unlist(purrr::map2(layout$wd, layout$base, \(wd, base) {
      files <- list.files(wd)
      files <- files[
        startsWith(files, paste0(base, "-")) |
          startsWith(files, paste0(base, "."))
      ]
      file.path(wd, files)
    }))
  )
  if (!shared) {
    existing <- setdiff(existing, data_tree)
  }
  existing <- unique(existing[file.exists(existing)])
  if (length(existing) == 0) {
    return(invisible())
  }
  if (!overwrite) {
    cli::cli_abort(
      c(
        "Output files with this prefix exist already.",
        "x" = "For example, {.file {utils::head(existing, 3)}}.",
        "i" = "Use a different {.arg prefix} or {.arg dir}, or set {.code overwrite = TRUE}."
      ),
      call = call
    )
  }
  file.remove(existing)
  invisible()
}

#' Count the existing chains of a model
#'
#' @param dir A string. The normalized output folder.
#' @param prefix A string. The prefix of the output files.
#' @param rundir `TRUE` or `FALSE`. The layout of the output files.
#' @return A whole number. The highest chain number with an input file, or 0
#'   if there are no chains.
#' @noRd
.count_chains <- function(dir, prefix, rundir) {
  if (rundir) {
    runs <- list.files(dir, pattern = "^run[0-9]+$")
    runs <- runs[file.exists(file.path(dir, runs, paste0(prefix, "-infile.txt")))]
    nums <- as.integer(stringr::str_remove(runs, "^run"))
  } else {
    pattern <- paste0("^r[0-9]+-", stringr::str_escape(prefix), "-infile\\.txt$")
    files <- list.files(dir, pattern = pattern)
    nums <- as.integer(stringr::str_match(files, "^r([0-9]+)-")[, 2])
  }
  if (length(nums) == 0) 0L else max(nums)
}

#' Read the last iteration in the screen output of BayesTraits
#'
#' @param stdout_file A string. The path of the `stdout` file.
#' @return A number. The last iteration, or 0 if there is no iteration yet.
#' @noRd
.current_iteration <- function(stdout_file) {
  size <- file.size(stdout_file)
  if (is.na(size) || size == 0) {
    return(0)
  }
  con <- file(stdout_file, "rb")
  on.exit(close(con))
  seek(con, max(0, size - 4096))
  txt <- rawToChar(readBin(con, "raw", 4096))
  lines <- stringr::str_split_1(txt, "\r?\n")
  its <- suppressWarnings(as.numeric(stringr::str_remove(lines, "\t.*$")))
  its <- its[!is.na(its)]
  if (length(its) == 0) 0 else its[[length(its)]]
}

#' Get the name of the model
#'
#' @param betas,scalars,trend `TRUE` or `FALSE`. The parts of the model.
#' @param call The environment of the function that the error message shows.
#' @return A string. The name of the model.
#' @noRd
.fabric_model <- function(betas, scalars, trend, call = rlang::caller_env()) {
  key <- paste(betas, scalars, trend)
  model <- switch(key,
    "FALSE FALSE FALSE" = "Brownian motion",
    "TRUE FALSE FALSE" = "Betas only",
    "FALSE TRUE FALSE" = "Scalars only",
    "TRUE TRUE FALSE" = "Fabric",
    "TRUE TRUE TRUE" = "Fabric + trend",
    "FALSE TRUE TRUE" = "Scalars + trend"
  )
  if (is.null(model)) {
    cli::cli_abort(
      c(
        "A global trend needs scalars.",
        "i" = "Set {.code scalars = TRUE} or {.code trend = FALSE}."
      ),
      call = call
    )
  }
  model
}

#' List the output files of all chains
#'
#' @param layout The tibble that `.run_layout()` makes.
#' @param model A string. The name of the model.
#' @return A tibble with the columns `model`, `chain`, `file` and `path`.
#' @noRd
.list_outputs <- function(layout, model) {
  levels <- c(
    "data",
    "tree",
    "infile",
    "Log",
    "VarRates",
    "Stones",
    "Schedule",
    "Output",
    "stdout"
  )
  rows <- purrr::map(seq_len(nrow(layout)), \(i) {
    wd <- layout$wd[[i]]
    base <- paste0(layout$base[[i]], "-")
    files <- list.files(wd)
    files <- files[startsWith(files, base)]
    files <- setdiff(files, basename(c(layout$data[[1]], layout$tree[[1]])))
    file <- stringr::str_remove(stringr::str_remove(files, stringr::fixed(base)), "\\..*$")
    tibble::tibble(
      model = model,
      chain = i,
      file = c("data", "tree", file),
      path = c(layout$data[[1]], layout$tree[[1]], file.path(wd, files))
    )
  })
  out <- purrr::list_rbind(rows)
  out <- out[file.exists(out$path), ]
  rank <- match(out$file, levels, nomatch = length(levels) + 1)
  out[order(out$chain, rank, out$file), ]
}

#' Make the input file for one chain
#'
#' @param betas,scalars,trend `TRUE` or `FALSE`. The parts of the model.
#' @param priors A named list of normalized prior strings.
#' @param beta_threshold A number. The threshold for `RJThreshold FabricBeta`.
#'   This command must stay after `Fabric`, because `Fabric` sets the
#'   threshold to -2 and BayesTraits reads the commands in sequence. If the
#'   two commands change places, BayesTraits ignores this threshold.
#' @param scalar_threshold A number, or `NA` to write no command. The
#'   threshold for `RJThreshold Node`. BayesTraits sets no threshold for the
#'   scalars, so the default is `NA`.
#' @param iterations A whole number. The total number of iterations, with the
#'   burn-in.
#' @param burnin,sample Whole numbers. The burn-in and the sampling frequency.
#' @param stones `NULL` or two whole numbers.
#' @param lock_model `TRUE` or `FALSE`.
#' @param seed A whole number. The seed of the chain.
#' @param save_trees `TRUE` or `FALSE`.
#' @param logfile A string. The base name of the BayesTraits output files.
#' @return A character vector with the lines of the input file.
#' @noRd
.make_infile <- function(
  betas,
  scalars,
  trend,
  priors,
  beta_threshold,
  scalar_threshold,
  iterations,
  burnin,
  sample,
  stones,
  lock_model,
  seed,
  save_trees,
  logfile
) {
  num <- \(x) format(x, scientific = FALSE, trim = TRUE)
  c(
    "7",
    "2",
    if (betas && scalars) "Fabric",
    if (betas && !scalars) "RJLocalTransform FabricBeta",
    if (scalars && !betas) "RJLocalTransform Node",
    if (betas) paste("RJThreshold FabricBeta", num(beta_threshold)),
    if (scalars && !is.na(scalar_threshold)) {
      paste("RJThreshold Node", num(scalar_threshold))
    },
    if (betas) paste("Prior FabricBeta", priors$beta),
    if (scalars) paste("Prior VRNode", priors$scalar),
    if (trend) c("GlobalTrend", paste("Prior GlobalTrend", priors$trend)),
    paste("Burnin", num(burnin)),
    paste("Iterations", num(iterations)),
    paste("Sample", num(sample)),
    if (!is.null(stones)) {
      paste("Stones", num(stones[[1]]), num(stones[[2]]))
    },
    if (lock_model) "RJLockModel",
    paste("Seed", num(seed)),
    paste("LogFile", logfile),
    if (save_trees) "SaveTrees",
    "Run"
  )
}

#' Read the seeds of existing input files
#'
#' @param infiles A character vector. The paths of the input files.
#' @return A numeric vector with the seeds of the input files that exist.
#' @noRd
.read_seeds <- function(infiles) {
  infiles <- infiles[file.exists(infiles)]
  lines <- unlist(purrr::map(infiles, readLines))
  lines <- lines[stringr::str_detect(lines, "^Seed ")]
  as.numeric(stringr::str_remove(lines, "^Seed "))
}

#' Rename the BayesTraits output files
#'
#' BayesTraits writes `<base>.Log.txt`, `<base>.VarRates.txt`, and so on. The
#' function changes the first `.` after the base name into `-`, for example
#' `<base>-Log.txt`.
#'
#' @param layout The tibble that `.run_layout()` makes.
#' @return `NULL`, invisibly.
#' @noRd
.rename_outputs <- function(layout) {
  for (i in seq_len(nrow(layout))) {
    wd <- layout$wd[[i]]
    base <- layout$base[[i]]
    files <- list.files(wd)
    files <- files[startsWith(files, paste0(base, "."))]
    new <- paste0(base, "-", stringr::str_sub(files, nchar(base) + 2))
    file.rename(file.path(wd, files), file.path(wd, new))
  }
  invisible()
}

#' Run the chains in parallel with a progress bar
#'
#' @param bt_path A string. The path of BayesTraits.
#' @param layout The tibble that `.run_layout()` makes.
#' @param ncores A whole number. The number of chains to run at the same time.
#' @param total_its A number. The total number of iterations of one chain,
#'   with the stepping-stone sampler.
#' @return `NULL`, invisibly.
#' @noRd
.run_chains <- function(bt_path, layout, ncores, total_its) {
  n <- nrow(layout)
  pending <- seq_len(n)
  procs <- vector("list", n)
  finished <- logical(n)
  on.exit(
    for (p in procs) {
      if (!is.null(p) && p$is_alive()) p$kill()
    },
    add = TRUE
  )
  n_done <- 0
  cli::cli_progress_bar(
    format = "Running BayesTraits {cli::pb_bar} {cli::pb_percent} | {n_done}/{n} chain{?s} done | ETA {cli::pb_eta}",
    total = n * total_its,
    clear = FALSE
  )
  repeat {
    started <- which(!finished & !purrr::map_lgl(procs, is.null))
    running <- started[purrr::map_lgl(procs[started], \(p) p$is_alive())]
    finished[setdiff(started, running)] <- TRUE
    n_done <- sum(finished)
    while (length(running) < ncores && length(pending) > 0) {
      i <- pending[[1]]
      pending <- pending[-1]
      procs[[i]] <- processx::process$new(
        command = bt_path,
        args = c(layout$tree_arg[[i]], layout$data_arg[[i]]),
        stdin = layout$infile[[i]],
        stdout = layout$stdout[[i]],
        stderr = "2>&1",
        wd = layout$wd[[i]],
        cleanup = TRUE
      )
      running <- c(running, i)
    }
    its <- purrr::map_dbl(seq_len(n), \(i) {
      if (finished[[i]]) {
        total_its
      } else if (is.null(procs[[i]])) {
        0
      } else {
        .current_iteration(layout$stdout[[i]])
      }
    })
    cli::cli_progress_update(
      set = min(sum(pmin(its, total_its)), n * total_its)
    )
    if (all(finished)) {
      break
    }
    Sys.sleep(1)
  }
  cli::cli_progress_done()
  invisible()
}

#' Make the file layout of the chains
#'
#' BayesTraits reads the `LogFile` name in the input file up to the first
#' space, and the output folder can contain spaces. So each chain runs in its
#' own working folder, with relative names for the tree, the data and the
#' output files. The data file and the tree file are in the folder of chain 1.
#'
#' @param dir A string. The normalized output folder.
#' @param prefix A string. The prefix of the output files.
#' @param chains An integer vector. The numbers of the chains.
#' @param rundir `TRUE` or `FALSE`. The layout of the output files.
#' @return A tibble with one row for each chain and the columns `wd` (the
#'   working folder), `base` (the base name of the output files), `infile`,
#'   `stdout`, `data` and `tree` (full paths), and `data_arg` and `tree_arg`
#'   (paths relative to `wd`).
#' @noRd
.run_layout <- function(dir, prefix, chains, rundir) {
  tag <- formatC(chains, width = 2, flag = "0")
  data_name <- paste0(prefix, "-data.txt")
  tree_name <- paste0(prefix, "-tree.nex")
  if (rundir) {
    wd <- file.path(dir, paste0("run", tag))
    base <- rep(prefix, length(chains))
    home <- file.path(dir, "run01")
    shared <- file.path("..", "run01")
    data_arg <- ifelse(chains == 1, data_name, file.path(shared, data_name))
    tree_arg <- ifelse(chains == 1, tree_name, file.path(shared, tree_name))
  } else {
    wd <- rep(dir, length(chains))
    base <- paste0("r", tag, "-", prefix)
    home <- dir
    data_arg <- rep(data_name, length(chains))
    tree_arg <- rep(tree_name, length(chains))
  }
  tibble::tibble(
    wd = wd,
    base = base,
    infile = file.path(wd, paste0(base, "-infile.txt")),
    stdout = file.path(wd, paste0(base, "-stdout.txt")),
    data = file.path(home, data_name),
    tree = file.path(home, tree_name),
    data_arg = data_arg,
    tree_arg = tree_arg
  )
}
