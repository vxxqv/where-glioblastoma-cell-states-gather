lock_spatial_program <- function(program, path = "models/locked_spatial_program.tsv", overwrite = FALSE) {
  assert_no_missing(program, c("gene_symbol", "direction", "source_cohorts"), "spatial program")
  if (file.exists(path) && !overwrite) cli::cli_abort("Locked program already exists; refusing to overwrite.")
  atomic_write_tsv(program, path)
  hash <- sha256_file(path)
  writeLines(hash, paste0(path, ".sha256"))
  list(path = path, sha256 = hash)
}

verify_locked_program <- function(path = "models/locked_spatial_program.tsv") {
  hash_path <- paste0(path, ".sha256")
  if (!file.exists(path) || !file.exists(hash_path)) cli::cli_abort("Locked program or hash is missing.")
  expected <- trimws(readLines(hash_path, warn = FALSE)[1])
  observed <- sha256_file(path)
  if (!identical(expected, observed)) cli::cli_abort("Locked spatial program hash mismatch.")
  readr::read_tsv(path, show_col_types = FALSE)
}

paired_recurrence_test <- function(scores, patient = "patient_id", context = "disease_context", value = "program_score") {
  assert_columns(scores, c(patient, context, value), "recurrence scores")
  wide <- scores |>
    dplyr::select(dplyr::all_of(c(patient, context, value))) |>
    tidyr::pivot_wider(names_from = dplyr::all_of(context), values_from = dplyr::all_of(value))
  assert_columns(wide, c("primary", "recurrent"), "paired recurrence data")
  test <- stats::wilcox.test(wide$recurrent, wide$primary, paired = TRUE, exact = FALSE, conf.int = TRUE)
  tibble::tibble(n_pairs = sum(stats::complete.cases(wide$primary, wide$recurrent)), median_change = stats::median(wide$recurrent - wide$primary, na.rm = TRUE), p_value = test$p.value)
}

patient_bootstrap <- function(data, statistic, patient_col = "patient_id", replicates = 2000L, seed = 19082019) {
  patients <- unique(data[[patient_col]])
  withr::with_seed(seed, replicate(replicates, {
    draw <- sample(patients, length(patients), replace = TRUE)
    boot <- dplyr::bind_rows(lapply(seq_along(draw), function(i) dplyr::mutate(data[data[[patient_col]] == draw[i], , drop = FALSE], bootstrap_patient = i)))
    statistic(boot)
  }))
}

