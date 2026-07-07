sonpatki_visium_paths <- function(data_dir = "data_raw/sonpatki_2026/visium") {
  c(
    matrix = file.path(data_dir, "matrix.mtx.gz"),
    features = file.path(data_dir, "features.tsv.gz"),
    barcodes = file.path(data_dir, "barcodes.tsv.gz"),
    metadata = file.path(data_dir, "meta.tsv"),
    coordinates = file.path(data_dir, "Visium.coords.tsv.gz")
  )
}

read_sonpatki_visium <- function(data_dir = "data_raw/sonpatki_2026/visium", gbm_only = TRUE) {
  paths <- sonpatki_visium_paths(data_dir)
  missing_paths <- paths[!file.exists(paths)]
  if (length(missing_paths)) cli::cli_abort("Sonpatki source files are missing: {paste(missing_paths, collapse=', ')}")
  features <- readr::read_tsv(
    paths[["features"]],
    col_names = "gene_symbol",
    col_types = readr::cols(gene_symbol = readr::col_character()),
    progress = FALSE
  )
  barcodes <- readr::read_tsv(
    paths[["barcodes"]],
    col_names = "feature_id",
    col_types = readr::cols(feature_id = readr::col_character()),
    progress = FALSE
  )
  coordinates <- readr::read_tsv(
    paths[["coordinates"]],
    col_names = c("feature_id", "x_coord", "y_coord"),
    col_types = readr::cols(feature_id = readr::col_character(), x_coord = readr::col_double(), y_coord = readr::col_double()),
    progress = FALSE
  )
  source_metadata <- utils::read.delim(paths[["metadata"]], check.names = FALSE, stringsAsFactors = FALSE)
  names(source_metadata)[[1]] <- "feature_id"
  source_metadata <- tibble::as_tibble(source_metadata)
  required_source <- c(
    "feature_id", "orig.ident", "sample", "source", "Diagnosis", "IDH1", "nCount_Spatial",
    "nFeature_Spatial", "inferCNV", "greenwald_metaprograms", "metaprogram", "AF", "AF_CNV"
  )
  assert_no_missing(source_metadata, required_source, "Sonpatki metadata")
  if (anyDuplicated(features$gene_symbol) || anyDuplicated(barcodes$feature_id) || anyDuplicated(coordinates$feature_id) || anyDuplicated(source_metadata$feature_id)) {
    cli::cli_abort("Sonpatki genes, barcodes, coordinates, or metadata contain duplicated identifiers.")
  }
  if (!identical(barcodes$feature_id, coordinates$feature_id) || !identical(barcodes$feature_id, source_metadata$feature_id)) {
    cli::cli_abort("Sonpatki barcode, coordinate, and metadata rows disagree.")
  }
  counts <- local({
    connection <- gzfile(paths[["matrix"]], "rt")
    on.exit(close(connection))
    Matrix::readMM(connection)
  })
  counts <- methods::as(counts, "CsparseMatrix")
  if (nrow(counts) != nrow(features) || ncol(counts) != nrow(barcodes)) {
    cli::cli_abort("Sonpatki matrix dimensions disagree with feature or barcode files.")
  }
  selected <- rep(TRUE, nrow(source_metadata))
  if (isTRUE(gbm_only)) selected <- source_metadata$Diagnosis == "Glioblastoma multiforme" & source_metadata$IDH1 == "WT"
  if (!any(selected)) cli::cli_abort("No eligible Sonpatki spots remain after cohort selection.")
  counts <- counts[, selected, drop = FALSE]
  source_metadata <- source_metadata[selected, , drop = FALSE]
  coordinates <- coordinates[selected, , drop = FALSE]
  barcodes <- barcodes[selected, , drop = FALSE]
  rownames(counts) <- features$gene_symbol
  colnames(counts) <- barcodes$feature_id
  mitochondrial <- startsWith(toupper(features$gene_symbol), "MT-")
  total_counts <- as.numeric(Matrix::colSums(counts))
  mitochondrial_counts <- if (any(mitochondrial)) as.numeric(Matrix::colSums(counts[mitochondrial, , drop = FALSE])) else rep(0, ncol(counts))
  percent_mt <- dplyr::if_else(total_counts > 0, 100 * mitochondrial_counts / total_counts, 0)
  malignant_annotation <- grepl("[(]malig[.][)]", source_metadata$greenwald_metaprograms)
  metadata <- tibble::tibble(
    dataset_id = "sonpatki_2026",
    patient_id = source_metadata$sample,
    sample_id = source_metadata$orig.ident,
    platform = "Visium",
    disease_context = "primary IDH-wildtype glioblastoma",
    feature_id = source_metadata$feature_id,
    x_coord = coordinates$x_coord,
    y_coord = coordinates$y_coord,
    coordinate_unit = "source_visium_layout",
    source_platform = source_metadata$source,
    source_diagnosis = source_metadata$Diagnosis,
    source_idh1 = source_metadata$IDH1,
    source_anatomical_feature = source_metadata$AF,
    source_anatomical_feature_cnv = source_metadata$AF_CNV,
    source_metaprogram = source_metadata$metaprogram,
    source_greenwald_metaprogram = source_metadata$greenwald_metaprograms,
    source_malignancy = dplyr::if_else(malignant_annotation, "malignant", "non_malignant_annotation"),
    cna_malignancy_score = as.numeric(source_metadata$inferCNV),
    total_counts = total_counts,
    detected_features = as.numeric(source_metadata$nFeature_Spatial),
    percent_mt = percent_mt
  )
  metadata <- validate_canonical_metadata(metadata)
  genes <- tibble::tibble(gene_id = features$gene_symbol, gene_symbol = features$gene_symbol, feature_type = "Gene Expression")
  list(counts = counts, genes = genes, metadata = metadata, source_metadata = source_metadata, source_files = unname(paths))
}

audit_sonpatki_visium <- function(object) {
  tibble::tibble(
    dataset_id = unique(object$metadata$dataset_id),
    patients = dplyr::n_distinct(object$metadata$patient_id),
    sections = dplyr::n_distinct(object$metadata$sample_id),
    genes = nrow(object$counts),
    spots = ncol(object$counts),
    nonzero_counts = Matrix::nnzero(object$counts),
    median_total_counts = stats::median(object$metadata$total_counts),
    median_detected_features = stats::median(object$metadata$detected_features),
    median_percent_mt = stats::median(object$metadata$percent_mt),
    malignant_source_annotations = sum(object$metadata$source_malignancy == "malignant")
  )
}

read_sonpatki_visium_section <- function(section_row, features_path = "data_raw/sonpatki_2026/visium/features.tsv.gz") {
  if (nrow(section_row) != 1L) cli::cli_abort("Exactly one Sonpatki section row is required.")
  required <- c("section_id", "patient_id", "matrix_path", "metadata_path", "coordinates_path", "barcodes_path")
  assert_no_missing(section_row, required, "Sonpatki section row")
  paths <- unlist(section_row[required[3:6]], use.names = FALSE)
  missing_paths <- paths[!file.exists(paths)]
  if (length(missing_paths)) cli::cli_abort("Sonpatki section files are missing: {paste(missing_paths, collapse=', ')}")
  features <- readr::read_tsv(features_path, col_names = "gene_symbol", col_types = readr::cols(gene_symbol = readr::col_character()), progress = FALSE)
  barcodes <- readr::read_tsv(section_row$barcodes_path, col_names = "feature_id", col_types = readr::cols(feature_id = readr::col_character()), progress = FALSE)
  coordinates <- readr::read_tsv(
    section_row$coordinates_path,
    col_names = c("feature_id", "x_coord", "y_coord"),
    col_types = readr::cols(feature_id = readr::col_character(), x_coord = readr::col_double(), y_coord = readr::col_double()),
    progress = FALSE
  )
  source_metadata <- readr::read_tsv(section_row$metadata_path, show_col_types = FALSE, progress = FALSE)
  names(source_metadata)[[1]] <- "feature_id"
  counts <- local({
    connection <- gzfile(section_row$matrix_path, "rt")
    on.exit(close(connection))
    Matrix::readMM(connection)
  })
  counts <- methods::as(counts, "CsparseMatrix")
  if (nrow(counts) != nrow(features) || ncol(counts) != nrow(barcodes)) cli::cli_abort("Sonpatki section dimensions disagree for {section_row$section_id}.")
  if (!identical(barcodes$feature_id, coordinates$feature_id) || !identical(barcodes$feature_id, source_metadata$feature_id)) cli::cli_abort("Sonpatki section rows disagree for {section_row$section_id}.")
  rownames(counts) <- features$gene_symbol
  colnames(counts) <- barcodes$feature_id
  malignant_annotation <- grepl("[(]malig[.][)]", source_metadata$greenwald_metaprograms)
  metadata <- tibble::tibble(
    dataset_id = "sonpatki_2026",
    patient_id = section_row$patient_id,
    sample_id = section_row$section_id,
    platform = "Visium",
    disease_context = "primary IDH-wildtype glioblastoma",
    feature_id = source_metadata$feature_id,
    x_coord = coordinates$x_coord,
    y_coord = coordinates$y_coord,
    coordinate_unit = "source_visium_layout",
    source_platform = source_metadata$source,
    source_diagnosis = source_metadata$Diagnosis,
    source_idh1 = source_metadata$IDH1,
    source_anatomical_feature = source_metadata$AF,
    source_anatomical_feature_cnv = source_metadata$AF_CNV,
    source_metaprogram = source_metadata$metaprogram,
    source_greenwald_metaprogram = source_metadata$greenwald_metaprograms,
    source_malignancy = dplyr::if_else(malignant_annotation, "malignant", "non_malignant_annotation"),
    cna_malignancy_score = as.numeric(source_metadata$inferCNV),
    total_counts = as.numeric(source_metadata$nCount_Spatial),
    detected_features = as.numeric(source_metadata$nFeature_Spatial),
    percent_mt = NA_real_
  )
  metadata <- validate_canonical_metadata(metadata)
  genes <- tibble::tibble(gene_id = features$gene_symbol, gene_symbol = features$gene_symbol, feature_type = "Gene Expression")
  list(counts = counts, genes = genes, metadata = metadata, source_metadata = source_metadata)
}
