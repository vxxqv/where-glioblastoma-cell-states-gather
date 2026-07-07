load_niche_signatures <- function(curated_path = "metadata/signatures/niche_curated.tsv") {
  require_namespaces("msigdbr", "Hallmark gene sets are required for the primary hypoxia and glycolysis axes.")
  hallmark <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H") |>
    dplyr::filter(.data$gs_name %in% c("HALLMARK_HYPOXIA", "HALLMARK_GLYCOLYSIS")) |>
    dplyr::group_by(.data$gs_name) |>
    dplyr::summarise(genes = list(unique(.data$gene_symbol)), .groups = "drop")
  primary <- setNames(hallmark$genes, c(HALLMARK_HYPOXIA = "hypoxia_score", HALLMARK_GLYCOLYSIS = "glycolysis_score")[hallmark$gs_name])
  curated <- readr::read_tsv(curated_path, show_col_types = FALSE)
  assert_no_missing(curated, c("axis", "gene_symbol", "role", "evidence_note"), "curated niche signatures")
  c(primary, split(curated$gene_symbol, curated$axis))
}

score_niche_axes <- function(sce, signatures, outcome_signatures, assay = "logcounts") {
  overlap <- audit_signature_overlap(outcome_signatures, signatures)
  coverage <- signature_coverage(overlap$signatures, rownames(sce))
  if (any(coverage$coverage < 0.50)) cli::cli_abort("Niche signature coverage below 50%: {paste(coverage$signature[coverage$coverage < 0.50], collapse=', ')}")
  scored <- score_ucell(sce, overlap$signatures, assay = assay, name_suffix = "_niche_UCell")
  attr(scored, "signature_overlap_audit") <- overlap$audit
  scored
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
