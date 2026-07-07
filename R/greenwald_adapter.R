greenwald_companion_path <- function(counts_path, suffix) {
  path <- sub("_matrix[.]mtx[.]gz$", suffix, counts_path)
  if (identical(path, counts_path)) cli::cli_abort("Greenwald counts filename does not follow the declared GEO pattern.")
  path
}

read_gzip_text <- function(path) {
  connection <- gzfile(path, "rt")
  on.exit(close(connection))
  paste(readLines(connection, warn = FALSE), collapse = "\n")
}

collapse_greenwald_gene_symbols <- function(counts, genes) {
  assert_columns(genes, c("gene_id", "gene_symbol", "feature_type"), "Greenwald features")
  if (nrow(counts) != nrow(genes)) cli::cli_abort("Greenwald counts and feature rows disagree.")
  symbols <- trimws(genes$gene_symbol)
  if (any(is.na(symbols) | symbols == "")) cli::cli_abort("Greenwald gene symbols cannot be missing.")
  unique_symbols <- unique(symbols)
  if (length(unique_symbols) == length(symbols)) {
    rownames(counts) <- symbols
    return(methods::as(counts, "CsparseMatrix"))
  }
  map <- Matrix::sparseMatrix(
    i = match(symbols, unique_symbols),
    j = seq_along(symbols),
    x = 1,
    dims = c(length(unique_symbols), length(symbols)),
    dimnames = list(unique_symbols, genes$gene_id)
  )
  collapsed <- map %*% counts
  methods::as(collapsed, "CsparseMatrix")
}

read_greenwald_visium_sample <- function(sample_row, spot_diameter_um = 55) {
  if (nrow(sample_row) != 1L) cli::cli_abort("Exactly one sample-manifest row is required.")
  assert_no_missing(
    sample_row,
    c("dataset_id", "patient_id", "sample_id", "platform", "disease_context", "counts_path", "metadata_path"),
    "Greenwald sample row"
  )
  if (!is.finite(spot_diameter_um) || spot_diameter_um <= 0) cli::cli_abort("spot_diameter_um must be positive.")
  counts_path <- sample_row$counts_path[[1]]
  positions_path <- sample_row$metadata_path[[1]]
  features_path <- greenwald_companion_path(counts_path, "_features.tsv.gz")
  barcodes_path <- greenwald_companion_path(counts_path, "_barcodes.tsv.gz")
  scalefactors_path <- greenwald_companion_path(counts_path, "_scalefactors_json.json.gz")
  metrics_path <- greenwald_companion_path(counts_path, "_metrics.csv.gz")
  image_path <- greenwald_companion_path(counts_path, "_tissue_lowres_image.png.gz")
  required_paths <- c(counts_path, positions_path, features_path, barcodes_path, scalefactors_path)
  missing_paths <- required_paths[!file.exists(required_paths)]
  if (length(missing_paths)) cli::cli_abort("Greenwald source files are missing: {paste(missing_paths, collapse=', ')}")
  counts <- local({
    connection <- gzfile(counts_path, "rt")
    on.exit(close(connection))
    Matrix::readMM(connection)
  })
  counts <- methods::as(counts, "CsparseMatrix")
  features <- readr::read_tsv(
    features_path,
    col_names = c("gene_id", "gene_symbol", "feature_type"),
    col_types = readr::cols(.default = readr::col_character()),
    progress = FALSE
  )
  barcodes <- readr::read_tsv(
    barcodes_path,
    col_names = "barcode",
    col_types = readr::cols(.default = readr::col_character()),
    progress = FALSE
  )
  positions <- readr::read_csv(
    positions_path,
    col_names = c("barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"),
    col_types = readr::cols(
      barcode = readr::col_character(),
      .default = readr::col_double()
    ),
    progress = FALSE
  )
  if (nrow(features) != nrow(counts) || nrow(barcodes) != ncol(counts)) cli::cli_abort("Greenwald matrix dimensions disagree with feature or barcode files.")
  if (anyDuplicated(features$gene_id) || anyDuplicated(barcodes$barcode) || anyDuplicated(positions$barcode)) cli::cli_abort("Greenwald feature, barcode, or position identifiers are duplicated.")
  position_index <- match(barcodes$barcode, positions$barcode)
  if (anyNA(position_index)) cli::cli_abort("At least one filtered Greenwald barcode lacks spatial coordinates.")
  positions <- positions[position_index, , drop = FALSE]
  if (any(positions$in_tissue != 1)) cli::cli_abort("Filtered Greenwald barcodes must be marked in tissue.")
  scalefactors <- jsonlite::fromJSON(read_gzip_text(scalefactors_path))
  fullres_diameter <- scalefactors$spot_diameter_fullres
  if (length(fullres_diameter) != 1L || !is.finite(fullres_diameter) || fullres_diameter <= 0) cli::cli_abort("Greenwald spot diameter scale is invalid.")
  rownames(counts) <- features$gene_id
  colnames(counts) <- barcodes$barcode
  total_counts <- as.numeric(Matrix::colSums(counts))
  detected_features <- as.numeric(Matrix::colSums(counts > 0))
  mitochondrial <- startsWith(toupper(features$gene_symbol), "MT-")
  mitochondrial_counts <- if (any(mitochondrial)) as.numeric(Matrix::colSums(counts[mitochondrial, , drop = FALSE])) else rep(0, ncol(counts))
  percent_mt <- dplyr::if_else(total_counts > 0, 100 * mitochondrial_counts / total_counts, 0)
  metadata <- tibble::tibble(
    dataset_id = sample_row$dataset_id[[1]],
    patient_id = sample_row$patient_id[[1]],
    sample_id = sample_row$sample_id[[1]],
    platform = sample_row$platform[[1]],
    disease_context = sample_row$disease_context[[1]],
    feature_id = barcodes$barcode,
    x_coord = positions$pxl_col_in_fullres / fullres_diameter * spot_diameter_um,
    y_coord = positions$pxl_row_in_fullres / fullres_diameter * spot_diameter_um,
    coordinate_unit = "micrometre",
    array_row = positions$array_row,
    array_col = positions$array_col,
    source_fullres_x = positions$pxl_col_in_fullres,
    source_fullres_y = positions$pxl_row_in_fullres,
    source_region_annotation = sample_row$source_region_annotation[[1]],
    mgmt_status = sample_row$mgmt_status[[1]],
    total_counts = total_counts,
    detected_features = detected_features,
    percent_mt = percent_mt
  )
  metadata <- validate_canonical_metadata(metadata)
  metrics <- if (file.exists(metrics_path)) readr::read_csv(metrics_path, show_col_types = FALSE, progress = FALSE) else NULL
  list(
    counts = counts,
    genes = features,
    metadata = metadata,
    scalefactors = scalefactors,
    metrics = metrics,
    image_path = if (file.exists(image_path)) image_path else NA_character_,
    source_files = c(counts_path, features_path, barcodes_path, positions_path, scalefactors_path)
  )
}

audit_greenwald_visium_samples <- function(samples, spot_diameter_um = 55) {
  selected <- dplyr::filter(samples, .data$dataset_id == "greenwald_2024")
  if (!nrow(selected)) cli::cli_abort("No Greenwald samples are present in the sample manifest.")
  purrr::map_dfr(seq_len(nrow(selected)), function(index) {
    object <- read_greenwald_visium_sample(selected[index, , drop = FALSE], spot_diameter_um)
    summary <- tibble::tibble(
      dataset_id = object$metadata$dataset_id[[1]],
      patient_id = object$metadata$patient_id[[1]],
      sample_id = object$metadata$sample_id[[1]],
      source_region_annotation = object$metadata$source_region_annotation[[1]],
      genes = nrow(object$counts),
      spots = ncol(object$counts),
      nonzero_counts = Matrix::nnzero(object$counts),
      median_total_counts = stats::median(object$metadata$total_counts),
      median_detected_features = stats::median(object$metadata$detected_features),
      median_percent_mt = stats::median(object$metadata$percent_mt),
      x_span_um = diff(range(object$metadata$x_coord)),
      y_span_um = diff(range(object$metadata$y_coord))
    )
    rm(object)
    gc(FALSE)
    summary
  })
}

score_greenwald_visium_sample <- function(object, signatures, minimum_coverage = 0.60) {
  counts <- collapse_greenwald_gene_symbols(object$counts, object$genes)
  scored <- score_ucell_matrix(counts, signatures, minimum_coverage = minimum_coverage)
  if (!identical(rownames(scored$scores), object$metadata$feature_id)) cli::cli_abort("Greenwald score rows do not match spatial metadata.")
  modules <- tibble::as_tibble(scored$scores) |>
    dplyr::rename(
      ac_module_score = AC,
      opc_module_score = OPC,
      npc1_module_score = NPC1,
      npc2_module_score = NPC2,
      mes1_module_score = MES1,
      mes2_module_score = MES2
    )
  collapsed <- collapse_state_modules(tibble::as_tibble(scored$scores)) |>
    dplyr::rename(npc_score = NPC, opc_score = OPC, ac_score = AC, mes_score = MES)
  probabilities <- state_scores_to_probabilities(dplyr::rename(collapsed, NPC = npc_score, OPC = opc_score, AC = ac_score, MES = mes_score))
  output <- dplyr::bind_cols(object$metadata, modules, collapsed, probabilities)
  output$state_entropy <- state_entropy(dplyr::select(output, dplyr::ends_with("_probability")))
  list(scores = output, coverage = scored$coverage)
}
