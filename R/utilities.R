`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

assert_columns <- function(x, columns, object = deparse(substitute(x))) {
  missing <- setdiff(columns, names(x))
  if (length(missing)) {
    cli::cli_abort(c(
      "{object} is missing required columns.",
      "x" = paste(missing, collapse = ", ")
    ))
  }
  invisible(x)
}

assert_no_missing <- function(x, columns, object = deparse(substitute(x))) {
  assert_columns(x, columns, object)
  bad <- columns[vapply(x[columns], function(z) any(is.na(z) | trimws(as.character(z)) == ""), logical(1))]
  if (length(bad)) cli::cli_abort("{object} has missing values in: {paste(bad, collapse=', ')}")
  invisible(x)
}

read_yaml_config <- function(path) {
  if (!file.exists(path)) cli::cli_abort("Configuration file not found: {.path {path}}")
  yaml::read_yaml(path)
}

softmax_rows <- function(x) {
  x <- as.matrix(x)
  x <- sweep(x, 1L, apply(x, 1L, max, na.rm = TRUE), "-")
  ex <- exp(x)
  out <- ex / rowSums(ex)
  if (any(!is.finite(out))) cli::cli_abort("Non-finite softmax probabilities.")
  out
}

logit <- function(p, eps = 1e-8) qlogis(pmin(1 - eps, pmax(eps, p)))
inv_logit <- function(x) plogis(x)

sha256_file <- function(path) {
  if (!file.exists(path)) cli::cli_abort("Cannot hash missing file: {.path {path}}")
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

atomic_write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = basename(path), tmpdir = dirname(path))
  readr::write_tsv(x, tmp, na = "")
  if (!file.rename(tmp, path)) cli::cli_abort("Atomic write failed for {.path {path}}")
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

write_json_sidecar <- function(path, target, inputs = character(), parameters = list()) {
  sidecar <- list(
    target = target,
    created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    git_commit = tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE), error = function(e) NA_character_),
    input_hashes = setNames(lapply(inputs[file.exists(inputs)], sha256_file), inputs[file.exists(inputs)]),
    parameters = parameters,
    r = R.version.string
  )
  out <- paste0(path, ".provenance.json")
  jsonlite::write_json(sidecar, out, auto_unbox = TRUE, pretty = TRUE, null = "null")
  out
}

mode_value <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA)
  names(sort(table(x), decreasing = TRUE))[1]
}

require_namespaces <- function(packages, why = NULL) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    msg <- paste0("Missing required packages: ", paste(missing, collapse = ", "))
    if (!is.null(why)) msg <- paste0(msg, ". ", why)
    cli::cli_abort(msg)
  }
  invisible(TRUE)
}

