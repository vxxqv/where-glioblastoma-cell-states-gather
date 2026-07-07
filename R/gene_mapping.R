harmonize_gene_symbols <- function(original_ids, map, dataset_id) {
  assert_columns(map, c("dataset_id", "original_gene_id", "mapped_symbol", "mapping_status"), "gene map")
  sub <- dplyr::filter(map, .data$dataset_id == dataset_id)
  if (anyDuplicated(sub$original_gene_id)) cli::cli_abort("Gene map has duplicated original IDs for {dataset_id}.")
  idx <- match(original_ids, sub$original_gene_id)
  mapped <- sub$mapped_symbol[idx]
  status <- sub$mapping_status[idx]
  status[is.na(status) | status == ""] <- "unmapped"
  tibble::tibble(
    original_gene_id = original_ids,
    mapped_symbol = mapped,
    mapping_status = status
  )
}

collapse_duplicate_genes <- function(counts, symbols, method = c("sum", "max_mean")) {
  method <- match.arg(method)
  if (length(symbols) != nrow(counts)) cli::cli_abort("symbols must match count-matrix rows.")
  if (any(is.na(symbols) | symbols == "")) cli::cli_abort("Mapped symbols contain missing values.")
  symbol_levels <- unique(symbols)
  groups <- split(seq_along(symbols), factor(symbols, levels = symbol_levels))
  if (method == "sum") {
    group_index <- match(symbols, symbol_levels)
    aggregator <- Matrix::sparseMatrix(
      i = group_index,
      j = seq_along(group_index),
      x = 1,
      dims = c(length(symbol_levels), length(symbols))
    )
    out <- aggregator %*% counts
  } else {
    keep <- vapply(groups, function(i) i[which.max(Matrix::rowMeans(counts[i, , drop = FALSE]))], integer(1))
    out <- counts[keep, , drop = FALSE]
  }
  rownames(out) <- symbol_levels
  out
}
