read_state_signatures <- function(path = "metadata/signatures/neftel2019_table_s2.tsv") {
  if (!file.exists(path)) cli::cli_abort("Authoritative Neftel Table S2 signature file is missing. See metadata/signatures/README.md.")
  x <- readr::read_tsv(path, show_col_types = FALSE)
  assert_no_missing(x, c("module", "gene_symbol", "source_doi", "source_table"), "state signature file")
  allowed <- c("AC", "OPC", "NPC1", "NPC2", "MES1", "MES2")
  if (!setequal(unique(x$module), allowed)) cli::cli_abort("State modules must be exactly: {paste(allowed, collapse=', ')}")
  if (anyDuplicated(x[c("module", "gene_symbol")])) cli::cli_abort("Duplicated module/gene pairs in state signatures.")
  split(x$gene_symbol, x$module)
}

signature_coverage <- function(signatures, available_genes) {
  purrr::imap_dfr(signatures, function(genes, name) {
    unique_genes <- unique(genes)
    if (!length(unique_genes)) cli::cli_abort("Signature {name} is empty.")
    present <- sum(unique_genes %in% available_genes)
    tibble::tibble(signature = name, total_genes = length(unique_genes), present_genes = present, coverage = present / length(unique_genes))
  })
}

score_ucell_matrix <- function(matrix, signatures, minimum_coverage = 0.60, max_rank = 1500, name_suffix = "_UCell") {
  require_namespaces(c("UCell", "BiocParallel"), "UCell is the frozen primary scoring method.")
  if (is.null(rownames(matrix)) || anyDuplicated(rownames(matrix))) cli::cli_abort("UCell input requires unique gene symbols as row names.")
  if (is.null(colnames(matrix)) || anyDuplicated(colnames(matrix))) cli::cli_abort("UCell input requires unique feature identifiers as column names.")
  coverage <- signature_coverage(signatures, rownames(matrix))
  if (any(coverage$coverage < minimum_coverage)) cli::cli_abort("State signature coverage below {minimum_coverage * 100}%: {paste(coverage$signature[coverage$coverage < minimum_coverage], collapse=', ')}")
  scores <- UCell::ScoreSignatures_UCell(
    matrix,
    features = signatures,
    maxRank = max_rank,
    name = name_suffix,
    missing_genes = "impute",
    BPPARAM = BiocParallel::SerialParam(),
    ncores = 1,
    force.gc = TRUE
  )
  expected <- paste0(names(signatures), name_suffix)
  if (!identical(colnames(scores), expected)) cli::cli_abort("UCell returned unexpected signature columns.")
  colnames(scores) <- names(signatures)
  if (!identical(rownames(scores), colnames(matrix))) cli::cli_abort("UCell returned scores in an unexpected row order.")
  if (any(!is.finite(scores)) || any(scores < 0) || any(scores > 1)) cli::cli_abort("UCell scores must be finite and lie in [0,1].")
  list(scores = scores, coverage = coverage)
}

score_ucell <- function(sce, signatures, assay = "counts", name_suffix = "_UCell") {
  require_namespaces(c("SingleCellExperiment", "SummarizedExperiment"), "A SingleCellExperiment is required for this scoring interface.")
  if (!assay %in% SummarizedExperiment::assayNames(sce)) cli::cli_abort("Requested UCell assay is missing: {assay}")
  result <- score_ucell_matrix(SummarizedExperiment::assay(sce, assay), signatures, name_suffix = name_suffix)
  for (column in colnames(result$scores)) SummarizedExperiment::colData(sce)[[column]] <- result$scores[, column]
  attr(sce, "signature_coverage") <- result$coverage
  sce
}

collapse_state_modules <- function(module_scores) {
  assert_columns(module_scores, c("AC", "OPC", "NPC1", "NPC2", "MES1", "MES2"), "module scores")
  tibble::tibble(
    AC = module_scores$AC,
    OPC = module_scores$OPC,
    NPC = pmax(module_scores$NPC1, module_scores$NPC2),
    MES = pmax(module_scores$MES1, module_scores$MES2)
  )
}

state_scores_to_probabilities <- function(state_scores, margin = 0.05, temperature = 0.1) {
  states <- c("NPC", "OPC", "AC", "MES")
  assert_columns(state_scores, states, "state scores")
  scores <- as.matrix(state_scores[states])
  if (any(!is.finite(scores))) cli::cli_abort("State scores contain non-finite values.")
  if (!is.finite(margin) || margin < 0 || margin > 1) cli::cli_abort("margin must lie in [0,1].")
  if (!is.finite(temperature) || temperature <= 0) cli::cli_abort("temperature must be positive.")
  centered <- sweep(scores, 1L, rowMeans(scores), "-") / temperature
  probs <- softmax_rows(centered)
  colnames(probs) <- paste0(tolower(states), "_probability")
  ord <- t(apply(probs, 1L, order, decreasing = TRUE))
  top <- states[ord[, 1L]]
  confidence <- probs[cbind(seq_len(nrow(probs)), ord[, 1L])] - probs[cbind(seq_len(nrow(probs)), ord[, 2L])]
  dplyr::bind_cols(
    tibble::as_tibble(probs),
    tibble::tibble(state_label = top, state_confidence = confidence, mixed_state = confidence < margin, mes_dominant = top == "MES" & confidence >= margin)
  )
}

state_entropy <- function(probabilities, epsilon = 1e-12) {
  p <- as.matrix(probabilities)
  if (any(!is.finite(p)) || any(p < 0) || any(abs(rowSums(p) - 1) > 1e-6)) {
    cli::cli_abort("State probabilities must be finite, non-negative, and row-normalized.")
  }
  -rowSums(p * log(p + epsilon)) / log(ncol(p))
}

audit_signature_overlap <- function(outcome_signatures, predictor_signatures, maximum_fraction_removed = 0.35) {
  outcome <- unique(unlist(outcome_signatures, use.names = FALSE))
  audit <- purrr::imap_dfr(predictor_signatures, function(genes, axis) {
    unique_genes <- unique(genes)
    overlap <- unique_genes %in% outcome
    tibble::tibble(axis = axis, gene_symbol = unique_genes, overlaps_outcome = overlap, original_n = length(unique_genes), overlap_n = sum(overlap), fraction_removed = sum(overlap) / length(unique_genes))
  })
  bad <- unique(audit$axis[audit$fraction_removed > maximum_fraction_removed])
  if (length(bad)) cli::cli_abort("Outcome/predictor signature overlap exceeds limit for: {paste(bad, collapse=', ')}")
  list(
    signatures = lapply(predictor_signatures, setdiff, y = outcome),
    audit = audit
  )
}
