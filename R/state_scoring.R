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

score_ucell <- function(sce, signatures, assay = "logcounts", name_suffix = "_UCell") {
  require_namespaces(c("UCell", "SingleCellExperiment"), "UCell is the frozen primary scoring method.")
  coverage <- signature_coverage(signatures, rownames(sce))
  if (any(coverage$coverage < 0.60)) cli::cli_abort("State signature coverage below 60%: {paste(coverage$signature[coverage$coverage < 0.60], collapse=', ')}")
  scored <- UCell::ScoreSignatures_UCell(sce, features = signatures, assay = assay, name = name_suffix)
  attr(scored, "signature_coverage") <- coverage
  scored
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
    overlap <- intersect(unique(genes), outcome)
    tibble::tibble(axis = axis, gene_symbol = overlap, original_n = length(unique(genes)), overlap_n = length(overlap), fraction_removed = length(overlap) / length(unique(genes)))
  })
  bad <- unique(audit$axis[audit$fraction_removed > maximum_fraction_removed])
  if (length(bad)) cli::cli_abort("Outcome/predictor signature overlap exceeds limit for: {paste(bad, collapse=', ')}")
  list(
    signatures = lapply(predictor_signatures, setdiff, y = outcome),
    audit = audit
  )
}
