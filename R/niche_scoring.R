load_niche_signatures <- function(hallmark_path = "metadata/signatures/msigdb_hallmark.tsv", curated_path = "metadata/signatures/niche_curated.tsv") {
  if (!file.exists(hallmark_path)) cli::cli_abort("Frozen MSigDB Hallmark signatures are missing: {.path {hallmark_path}}")
  hallmark <- readr::read_tsv(hallmark_path, show_col_types = FALSE)
  assert_columns(hallmark, c("axis", "gene_symbol", "gs_name", "db_version", "gs_url"), "Hallmark signatures")
  assert_no_missing(hallmark, c("axis", "gene_symbol", "gs_name", "db_version"), "Hallmark signatures")
  expected_primary <- c("hypoxia_score", "glycolysis_score")
  if (!setequal(unique(hallmark$axis), expected_primary)) cli::cli_abort("Frozen Hallmark axes are not the declared primary axes.")
  primary <- split(hallmark$gene_symbol, hallmark$axis)
  curated <- readr::read_tsv(curated_path, show_col_types = FALSE)
  assert_no_missing(curated, c("axis", "gene_symbol", "role", "evidence_note"), "curated niche signatures")
  axis_map <- c(mechano_ecm = "mechano_score", myeloid_tam = "myeloid_score", vascular = "vascular_score", invasive_neuronal = "invasive_neuronal_score")
  selected <- dplyr::filter(curated, .data$axis %in% names(axis_map))
  secondary <- split(selected$gene_symbol, unname(axis_map[selected$axis]))
  signatures <- c(primary, secondary)
  expected <- c("hypoxia_score", "glycolysis_score", "mechano_score", "myeloid_score", "vascular_score", "invasive_neuronal_score")
  if (!setequal(names(signatures), expected)) cli::cli_abort("Niche axes do not match the frozen six-axis model.")
  signatures[expected]
}

score_niche_matrix <- function(matrix, signatures, outcome_signatures, minimum_coverage = 0.50) {
  overlap <- audit_signature_overlap(outcome_signatures, signatures)
  coverage <- signature_coverage(overlap$signatures, rownames(matrix))
  if (any(coverage$coverage < minimum_coverage)) cli::cli_abort("Niche signature coverage below {minimum_coverage * 100}%: {paste(coverage$signature[coverage$coverage < minimum_coverage], collapse=', ')}")
  scored <- score_ucell_matrix(matrix, overlap$signatures, minimum_coverage = minimum_coverage, name_suffix = "_niche_UCell")
  list(scores = scored$scores, coverage = scored$coverage, overlap_audit = overlap$audit, signatures = overlap$signatures)
}

standardize_niche_scores <- function(meta, columns, group = "dataset_id") {
  assert_columns(meta, c(group, columns), "niche metadata")
  out <- dplyr::group_by(meta, .data[[group]]) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(columns), ~ {
      spread <- stats::sd(.x, na.rm = TRUE)
      if (!is.finite(spread) || spread == 0) cli::cli_abort("A niche axis is constant within a standardization group.")
      (.x - mean(.x, na.rm = TRUE)) / spread
    })) |>
    dplyr::ungroup()
  if (any(vapply(out[columns], function(x) any(!is.finite(x)), logical(1)))) cli::cli_abort("Niche standardization produced non-finite values.")
  out
}

clr_transform <- function(composition, pseudocount = 1e-6) {
  if (!is.finite(pseudocount) || pseudocount <= 0) cli::cli_abort("pseudocount must be positive.")
  x <- as.matrix(composition)
  if (any(!is.finite(x)) || any(x < 0)) cli::cli_abort("CLR inputs must be finite and non-negative.")
  x <- x + pseudocount
  logx <- log(x)
  sweep(logx, 1L, rowMeans(logx), "-")
}
