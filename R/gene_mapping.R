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
  groups <- split(seq_along(symbols), symbols)
  if (method == "sum") {
    out <- do.call(rbind, lapply(groups, function(i) Matrix::colSums(counts[i, , drop = FALSE])))
  } else {
    keep <- vapply(groups, function(i) i[which.max(Matrix::rowMeans(counts[i, , drop = FALSE]))], integer(1))
    out <- counts[keep, , drop = FALSE]
  }
  rownames(out) <- names(groups)
  out
}
