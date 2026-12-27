# Welcome message
.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    cli::format_inline(c(
      "\U0001F9F6 {.pkg sewist} {utils::packageVersion(pkgname)} \U0001F9A7 \n",
      "\U0002705 Visit the package website at {.url https://foersterst.github.io/sewist/} \n",
      "\U0001FAB2 Bugs/suggestions: {.url https://github.com/foersterst/sewist}"
    ))
  )
}

# Internals --------------------------------------------------------------

#' Get the folder of a software path
#'
#' @param path A string. The path of a folder or of a program in that folder.
#' @return A string. The folder that contains the programs.
#' @noRd
.as_dir <- function(path) {
  if (file.exists(path) && !dir.exists(path)) {
    return(dirname(path))
  }
  path
}

#' Check that an argument contains the paths of files that exist
#'
#' @param x The value that the user gave.
#' @param arg The name of the argument for the error message.
#' @param call The environment of the function that the error message shows.
#' @return `NULL`, invisibly.
#' @noRd
.check_files <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!is.character(x) || length(x) == 0 || anyNA(x)) {
    cli::cli_abort(
      "{.arg {arg}} must be a character vector of paths, not {.obj_type_friendly {x}}.",
      call = call
    )
  }
  missing <- x[!file.exists(x)]
  if (length(missing) > 0) {
    cli::cli_abort(
      c(
        "Can't find {length(missing)} file{?s} in {.arg {arg}}.",
        "x" = "Missing: {.file {utils::head(missing, 5)}}."
      ),
      call = call
    )
  }
  invisible()
}

#' Check that an argument is `TRUE` or `FALSE`
#'
#' @param x The value to check.
#' @param arg The name of the argument for the error message.
#' @param call The environment of the function that the error message shows.
#' @return `NULL`, invisibly.
#' @noRd
.check_flag <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!rlang::is_bool(x)) {
    cli::cli_abort(
      "{.arg {arg}} must be {.code TRUE} or {.code FALSE}, not {.obj_type_friendly {x}}.",
      call = call
    )
  }
  invisible()
}

#' Check the tree
#'
#' @param tree The tree that the user gave.
#' @param positive `TRUE` or `FALSE`. If `TRUE`, branches of length 0 are an
#'   error. If `FALSE`, they are a warning.
#' @param call The environment of the function that the error message shows.
#' @return The tree in cladewise order.
#' @noRd
.check_tree <- function(tree, positive = FALSE, call = rlang::caller_env()) {
  if (!inherits(tree, "phylo")) {
    cli::cli_abort(
      "{.arg tree} must be a {.cls phylo} object, not {.obj_type_friendly {tree}}.",
      call = call
    )
  }
  if (is.null(tree$edge.length)) {
    cli::cli_abort("{.arg tree} must have branch lengths.", call = call)
  }
  if (!ape::is.rooted(tree)) {
    cli::cli_abort("{.arg tree} must be rooted.", call = call)
  }
  if (!ape::is.binary(tree)) {
    cli::cli_abort(
      c(
        "{.arg tree} must be fully bifurcating.",
        "i" = "Resolve the polytomies, for example with {.fn ape::multi2di}."
      ),
      call = call
    )
  }
  if (any(tree$edge.length < 0)) {
    cli::cli_abort("{.arg tree} has negative branch lengths.", call = call)
  }
  n_zero <- sum(tree$edge.length == 0)
  if (n_zero > 0 && positive) {
    cli::cli_abort(
      c(
        "All branch lengths in {.arg tree} must be more than 0.",
        "x" = "{n_zero} branch{?es} {?has/have} a length of 0."
      ),
      call = call
    )
  }
  if (n_zero > 0) {
    cli::cli_warn(c(
      "{.arg tree} has {n_zero} branch{?es} of length 0.",
      "i" = "A beta on such a branch has t = 0. Make sure that this is what you want."
    ))
  }
  bad_tips <- tree$tip.label[
    !stringr::str_detect(tree$tip.label, "^[A-Za-z0-9_.-]+$")
  ]
  if (length(bad_tips) > 0) {
    cli::cli_abort(
      c(
        "Tip labels must contain only letters, digits, {.code _}, {.code .} or {.code -}.",
        "x" = "Problem tip{?s}: {.val {utils::head(bad_tips, 5)}}."
      ),
      call = call
    )
  }
  ape::reorder.phylo(tree, "cladewise")
}

#' Check that an argument contains whole numbers
#'
#' @param x The value to check.
#' @param min A number. The smallest permitted value.
#' @param arg The name of the argument for the error message.
#' @param call The environment of the function that the error message shows.
#' @return `NULL`, invisibly.
#' @noRd
.check_whole <- function(
  x,
  min,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (
    !is.numeric(x) ||
      length(x) < 1 ||
      anyNA(x) ||
      any(x != round(x)) ||
      any(x < min)
  ) {
    cli::cli_abort(
      "{.arg {arg}} must contain whole numbers of {min} or more.",
      call = call
    )
  }
  invisible()
}

#' Check the format of the data and code the missing values as NA
#'
#' @param data The data frame that the user gave.
#' @param call The environment of the function that the error message shows.
#' @return The data frame, with the species as character and the traits as
#'   numeric columns. The BayesTraits codes for missing values are `NA`.
#' @noRd
.clean_data <- function(data, call = rlang::caller_env()) {
  if (!is.data.frame(data) || ncol(data) < 2) {
    cli::cli_abort(
      "{.arg data} must be a data frame with 2 or more columns.",
      call = call
    )
  }
  data[[1]] <- as.character(data[[1]])
  if (anyNA(data[[1]])) {
    cli::cli_abort(
      "The first column of {.arg data} must contain a name for each species.",
      call = call
    )
  }
  for (i in seq_along(data)[-1]) {
    x <- data[[i]]
    if (is.character(x)) {
      x <- stringr::str_trim(x)
      x[x %in% c("-", "*", "?", "", "NA")] <- NA
      x <- suppressWarnings(as.numeric(x))
      bad <- !is.na(data[[i]]) & is.na(x) &
        !stringr::str_trim(data[[i]]) %in% c("-", "*", "?", "", "NA")
      if (any(bad)) {
        col <- names(data)[[i]]
        cli::cli_abort(
          c(
            "The column {.field {col}} of {.arg data} must be numeric.",
            "x" = "Values that are not numbers: {.val {unique(data[[i]][bad])}}."
          ),
          call = call
        )
      }
    } else if (!is.numeric(x)) {
      col <- names(data)[[i]]
      cli::cli_abort(
        "The column {.field {col}} of {.arg data} must be numeric, not {.obj_type_friendly {x}}.",
        call = call
      )
    }
    data[[i]] <- x
  }
  dups <- unique(data[[1]][duplicated(data[[1]])])
  if (length(dups) > 0) {
    cli::cli_abort(
      c(
        "{.arg data} has duplicate species: {.val {dups}}.",
        "i" = "Keep one row for each species."
      ),
      call = call
    )
  }
  data
}

#' Get the path of the sewist configuration file
#'
#' @return A string. The path of `software.dcf` in the user configuration
#'   folder of sewist.
#' @noRd
.config_file <- function() {
  file.path(tools::R_user_dir("sewist", "config"), "software.dcf")
}

#' Calculate the threshold of a reverse jump parameter
#'
#' The threshold gives one parameter a cost of `cost` at the highest point of
#' its prior: `-cost - log(max density)`. This is the procedure of the
#' BayesTraits manual. The BayesTraits parameters are: gamma shape scale;
#' weibull scale shape; lognormal zeta sigma; uniform min max; exp mean.
#'
#' @param prior A string. The normalized prior.
#' @param cost A number. The cost of one parameter.
#' @param what A string for the error messages: `"beta"` or `"scalar"`.
#' @param call The environment of the function that the error message shows.
#' @return A number. The threshold.
#' @noRd
.rj_threshold <- function(prior, cost, what = "beta", call = rlang::caller_env()) {
  p <- stringr::str_split_1(prior, " ")
  dist <- p[[1]]
  a <- as.numeric(p[[2]])
  b <- if (length(p) > 2) as.numeric(p[[3]]) else NA_real_
  no_max <- function() {
    cli::cli_abort(
      c(
        "The {what} prior {.val {prior}} has no highest point (shape < 1), so the cost has no threshold.",
        "i" = "Use a prior with a shape of 1 or more."
      ),
      call = call
    )
  }
  log_max <- switch(dist,
    gamma = {
      if (a < 1) {
        no_max()
      }
      stats::dgamma((a - 1) * b, shape = a, scale = b, log = TRUE)
    },
    weibull = {
      if (b < 1) {
        no_max()
      }
      stats::dweibull(
        a * ((b - 1) / b)^(1 / b),
        shape = b,
        scale = a,
        log = TRUE
      )
    },
    lognormal = stats::dlnorm(exp(a - b^2), meanlog = a, sdlog = b, log = TRUE),
    uniform = -log(b - a),
    exp = -log(a),
    cli::cli_abort(
      c(
        "Can't calculate the threshold for a {.val {dist}} {what} prior.",
        "i" = "Use a gamma, Weibull, lognormal, uniform or exponential prior."
      ),
      call = call
    )
  )
  -cost - log_max
}

#' Find the full path of one program
#'
#' @param program A string. The name of the program, without the `.exe`
#'   extension, for example `"BayesTraitsV5"`.
#' @param call The environment of the function that the error message shows.
#' @return A string. The full path of the program.
#' @noRd
.find_program <- function(program, call = rlang::caller_env()) {
  table <- .software_table()
  i <- which(vapply(table$programs, \(x) program %in% x, logical(1)))
  found <- .find_software(table$software[[i]])
  if (is.na(found$path)) {
    label <- table$label[[i]]
    cli::cli_abort(
      c(
        "Can't find {.field {label}}.",
        "i" = "Run {.run sewist::check_software()} to see the missing software.",
        "i" = "Use {.run sewist::install_software()} to install it.",
        "i" = "Or use {.fn sewist::set_software_path} to give its folder."
      ),
      call = call
    )
  }
  .program_path(found$path, program)
}

#' Find the folder of one software package
#'
#' The function looks in four places, in this order: the R option
#' `sewist.<software>`, the environment variable `SEWIST_<SOFTWARE>`, the
#' configuration file, and the system `PATH`. It uses the first folder that
#' has all the programs of the software package.
#'
#' @param software A string. One value of `.software_table()$software`.
#' @return A list with the elements `path` (the normalized folder) and
#'   `source` (`"option"`, `"envvar"`, `"config"` or `"path"`). Both elements
#'   are `NA` if the function can't find the software.
#' @noRd
.find_software <- function(software) {
  table <- .software_table()
  programs <- table$programs[[match(software, table$software)]]
  on_path <- Sys.which(programs[[1]])
  candidates <- c(
    option = getOption(paste0("sewist.", software), ""),
    envvar = Sys.getenv(paste0("SEWIST_", toupper(software))),
    config = .read_config()[[software]] %||% "",
    path = if (nzchar(on_path)) dirname(on_path) else ""
  )
  for (source in names(candidates)) {
    dir <- candidates[[source]]
    if (nzchar(dir) && length(.missing_programs(.as_dir(dir), programs)) == 0) {
      path <- normalizePath(.as_dir(dir), winslash = "/")
      return(list(path = path, source = source))
    }
  }
  list(path = NA_character_, source = NA_character_)
}

#' Fit Brownian motion with geiger
#'
#' @param tree The checked `ape::phylo` tree.
#' @param data The checked data frame with the columns `species` and `trait`.
#' @return A tibble with the columns `sigma2`, `root` and `loglik`.
#' @noRd
.fit_bm <- function(tree, data) {
  x <- stats::setNames(data$trait, data$species)
  fit <- geiger::fitContinuous(tree, x, model = "BM")
  tibble::tibble(
    sigma2 = fit$opt$sigsq,
    root = fit$opt$z0,
    loglik = fit$opt$lnL
  )
}

#' Align the cells of one table column
#'
#' @param header A string. The column header.
#' @param values A character vector. The formatted values.
#' @return A character vector with the header and the values, aligned to the
#'   right with the same width.
#' @noRd
.format_cells <- function(header, values) {
  format(c(header, values), justify = "right")
}

#' Format numbers with 4 significant digits
#'
#' @param x A numeric vector.
#' @return A character vector. The function does not use scientific notation.
#' @noRd
.format_number <- function(x) {
  formatC(x, digits = 4, format = "fg")
}

#' List the programs that are not in a folder
#'
#' @param dir A string. The folder to examine.
#' @param programs A character vector. The program names, without the `.exe`
#'   extension.
#' @return A character vector with the names of the programs that are not in
#'   `dir`.
#' @noRd
.missing_programs <- function(dir, programs) {
  programs[!file.exists(.program_path(dir, programs))]
}

#' Show a table in the console
#'
#' The function shows the table with one call on the cli stream, so the output
#' of progress bars can't come between the lines of the table.
#'
#' @param title A string. The text of the rule above the table.
#' @param columns A list of aligned character vectors, one for each column.
#'   The first element of each vector is the column header.
#' @param legend `NULL`, or a string to show below the table.
#' @return `NULL`, invisibly.
#' @noRd
.print_table <- function(title, columns, legend = NULL) {
  columns <- purrr::map(columns, \(x) {
    x[1] <- cli::col_cyan(x[1])
    x
  })
  cli::cli_verbatim(c(
    cli::rule(left = title),
    do.call(paste, c(columns, sep = "  ")),
    if (!is.null(legend)) c(" ", legend)
  ))
  invisible()
}

#' Make the full path of a program for the current operating system
#'
#' @param dir A string. The folder of the program.
#' @param program A character vector. The program names, without the `.exe`
#'   extension.
#' @return A character vector with the full paths. On Windows, the paths end
#'   in `.exe`.
#' @noRd
.program_path <- function(dir, program) {
  if (.Platform$OS.type == "windows") {
    program <- paste0(program, ".exe")
  }
  file.path(dir, program)
}

#' Read the configuration file
#'
#' @return A named list with one folder for each saved software package. The
#'   list is empty if the configuration file does not exist.
#' @noRd
.read_config <- function() {
  file <- .config_file()
  if (!file.exists(file)) {
    return(list())
  }
  as.list(read.dcf(file)[1, ])
}

#' Read the samples of a BayesTraits Log file
#'
#' The file has information lines, then a header line that starts with
#' `Iteration`, then one line for each sample. Models with a global trend add
#' a text field (`Global Trend`) at the end of each sample line, so the
#' function keeps only as many fields as the header has.
#'
#' @param log_file A string. The path of the `Log` file.
#' @param call The environment of the function that the error message shows.
#' @return A data frame with one numeric column for each field of the header.
#' @noRd
.read_log <- function(log_file, call = rlang::caller_env()) {
  lines <- readLines(log_file)
  header_row <- which(stringr::str_detect(lines, "^Iteration\t"))[1]
  if (is.na(header_row) || header_row == length(lines)) {
    cli::cli_abort(
      c(
        "Can't find the samples in {.file {log_file}}.",
        "i" = "Make sure that the chain finished."
      ),
      call = call
    )
  }
  strip <- \(x) stringr::str_remove(x, "\t+$")
  header <- stringr::str_split_1(strip(lines[[header_row]]), "\t")
  rows <- stringr::str_split(strip(lines[-seq_len(header_row)]), "\t")
  rows <- rows[lengths(rows) >= length(header)]
  values <- do.call(
    rbind,
    purrr::map(rows, \(x) suppressWarnings(as.numeric(x[seq_along(header)])))
  )
  colnames(values) <- header
  as.data.frame(values, check.names = FALSE)
}

#' Read the samples of several Log files with a progress bar
#'
#' @param logfile A character vector. The paths of the `Log` files.
#' @param call The environment of the function that the error message shows.
#' @return A list of data frames, one for each file.
#' @noRd
.read_logs <- function(logfile, call = rlang::caller_env()) {
  samples <- vector("list", length(logfile))
  cli::cli_progress_bar("Reading log files", total = length(logfile))
  for (i in seq_along(logfile)) {
    samples[[i]] <- .read_log(logfile[[i]], call = call)
    cli::cli_progress_update()
  }
  cli::cli_progress_done()
  samples
}

#' Get the table of software packages and their programs
#'
#' @return A tibble with the columns `software` (the internal name), `label`
#'   (the name for messages) and `programs` (a list of the programs that the
#'   software package must have).
#' @noRd
.software_table <- function() {
  tibble::tibble(
    software = c("bayestraits", "post_processor"),
    label = c("BayesTraits", "FabricPostProcessor"),
    programs = list(
      "BayesTraitsV5",
      c("FabricPostProcessor", "CombineFabric")
    )
  )
}

#' Validate the trait data for a model function
#'
#' The function does not change the data. It stops with an error if the data
#' are not ready, and points to [check_data()], which can fix them. It uses
#' only the first two columns of `data`.
#'
#' @param data The data frame that the user gave.
#' @param tree The checked `ape::phylo` tree.
#' @param call The environment of the function that the error message shows.
#' @return A data frame with the columns `species` and `trait`.
#' @noRd
.validate_data <- function(data, tree, call = rlang::caller_env()) {
  if (is.data.frame(data) && ncol(data) > 2) {
    cli::cli_inform(
      "Using the first 2 columns of {.arg data}. The function ignores the other columns."
    )
    data <- data[1:2]
  }
  data <- .clean_data(data, call = call)
  data <- data.frame(species = data[[1]], trait = data[[2]])
  missing <- data$species[is.na(data$trait)]
  if (length(missing) > 0) {
    cli::cli_abort(
      c(
        "{.arg data} has {length(missing)} species with missing values: {.val {utils::head(missing, 5)}}.",
        "i" = "Models with betas or scalars can't use missing data.",
        "i" = "Use {.fn check_data} to remove these species from the data and the tree."
      ),
      call = call
    )
  }
  not_in_tree <- setdiff(data$species, tree$tip.label)
  not_in_data <- setdiff(tree$tip.label, data$species)
  if (length(not_in_tree) > 0 || length(not_in_data) > 0) {
    cli::cli_abort(
      c(
        "The species in {.arg data} and the tips in {.arg tree} must be the same.",
        "x" = if (length(not_in_tree) > 0) {
          "{length(not_in_tree)} species not in the tree: {.val {utils::head(not_in_tree, 5)}}"
        },
        "x" = if (length(not_in_data) > 0) {
          "{length(not_in_data)} tip{?s} not in the data: {.val {utils::head(not_in_data, 5)}}"
        },
        "i" = "Use {.fn check_data} to make them the same."
      ),
      call = call
    )
  }
  data
}

#' Find the parameters that change during the chains
#'
#' @param samples A list of data frames, one for each chain.
#' @param logfile A character vector. The paths of the `Log` files, for the
#'   error messages.
#' @param call The environment of the function that the error message shows.
#' @return A character vector with the names of the parameters.
#' @noRd
.varying_params <- function(samples, logfile, call = rlang::caller_env()) {
  params <- setdiff(names(samples[[1]]), c("Iteration", "Tree No"))
  same <- purrr::map_lgl(samples, \(x) identical(names(x), names(samples[[1]])))
  if (!all(same)) {
    cli::cli_abort(
      c(
        "The log files must have the same parameters.",
        "x" = "Different from the first file: {.file {logfile[!same]}}.",
        "i" = "Use the log files of one model only."
      ),
      call = call
    )
  }
  all_samples <- purrr::list_rbind(samples)
  varies <- purrr::map_lgl(params, \(p) {
    length(unique(stats::na.omit(all_samples[[p]]))) > 1
  })
  if (!any(varies)) {
    cli::cli_abort(
      "No parameter changes during the chains.",
      call = call
    )
  }
  params[varies]
}

#' Write folders to the configuration file
#'
#' The function keeps the saved folders of the software packages that are not
#' in `paths`.
#'
#' @param paths A named list of folders. The names are values of
#'   `.software_table()$software`.
#' @return The path of the configuration file, invisibly.
#' @noRd
.write_config <- function(paths) {
  file <- .config_file()
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  config <- utils::modifyList(.read_config(), paths)
  writeLines(paste0(names(config), ": ", unlist(config)), file)
  invisible(file)
}
