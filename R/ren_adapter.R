read_ren_spatial <- function(path = "data_raw/ren_2023/ren_2023_processed.RDS", idh_wildtype_gbm_only = TRUE) {
  if (!file.exists(path)) cli::cli_abort("Ren source object is missing: {.path {path}}")
  object <- readRDS(path)
  object_attributes <- attributes(object)
  if (!all(c("assays", "meta.data") %in% names(object_attributes))) cli::cli_abort("Ren source object lacks assay or metadata slots.")
  assays <- object_attributes$assays
  if (!"SCT" %in% names(assays)) cli::cli_abort("Ren source object lacks the declared SCT assay.")
  assay_attributes <- attributes(assays[["SCT"]])
  if (!"counts" %in% names(assay_attributes)) cli::cli_abort("Ren SCT assay lacks a counts matrix.")
  counts <- methods::as(assay_attributes$counts, "CsparseMatrix")
  source_metadata <- tibble::as_tibble(object_attributes$meta.data, rownames = "feature_id")
  required_source <- c(
    "feature_id", "nCount_Spatial", "nFeature_Spatial", "percent.mito", "imagerow", "imagecol",
    "group", "IDH1", "module_id_Banksy", "RG_like", "Neuron", "AC", "AC_like", "OPC", "OPC_like",
    "OC_like", "MG_MP", "Pericyte_Endothelial", "B_cell"
  )
  assert_no_missing(source_metadata, required_source, "Ren metadata")
  if (!identical(source_metadata$feature_id, colnames(counts))) cli::cli_abort("Ren expression and metadata rows disagree.")
  if (anyDuplicated(source_metadata$feature_id) || anyDuplicated(rownames(counts))) cli::cli_abort("Ren spot or gene identifiers are duplicated.")
  selected <- startsWith(source_metadata$group, "GBM_")
  if (isTRUE(idh_wildtype_gbm_only)) selected <- selected & source_metadata$IDH1 == "wild"
  if (!any(selected)) cli::cli_abort("No eligible Ren spots remain after cohort selection.")
  counts <- counts[, selected, drop = FALSE]
  source_metadata <- source_metadata[selected, , drop = FALSE]
  metadata <- tibble::tibble(
    dataset_id = "ren_2023",
    patient_id = source_metadata$group,
    sample_id = source_metadata$group,
    platform = "Visium",
    disease_context = "IDH-wildtype glioblastoma",
    feature_id = source_metadata$feature_id,
    x_coord = as.numeric(source_metadata$imagecol),
    y_coord = as.numeric(source_metadata$imagerow),
    coordinate_unit = "source_image_pixel",
    source_idh1 = source_metadata$IDH1,
    source_banksy_module = as.character(source_metadata$module_id_Banksy),
    source_rg_like = as.numeric(source_metadata$RG_like),
    source_neuron = as.numeric(source_metadata$Neuron),
    source_ac = as.numeric(source_metadata$AC),
    source_ac_like = as.numeric(source_metadata$AC_like),
    source_opc = as.numeric(source_metadata$OPC),
    source_opc_like = as.numeric(source_metadata$OPC_like),
    source_oc_like = as.numeric(source_metadata$OC_like),
    source_mg_mp = as.numeric(source_metadata$MG_MP),
    source_pericyte_endothelial = as.numeric(source_metadata$Pericyte_Endothelial),
    source_b_cell = as.numeric(source_metadata$B_cell),
    total_counts = as.numeric(source_metadata$nCount_Spatial),
    detected_features = as.numeric(source_metadata$nFeature_Spatial),
    percent_mt = as.numeric(source_metadata$percent.mito)
  )
  metadata <- validate_canonical_metadata(metadata)
  genes <- tibble::tibble(gene_id = rownames(counts), gene_symbol = rownames(counts), feature_type = "Gene Expression")
  list(counts = counts, genes = genes, metadata = metadata, source_metadata = source_metadata, source_file = path)
}

audit_ren_spatial <- function(object) {
  tibble::tibble(
    dataset_id = unique(object$metadata$dataset_id),
    patients = dplyr::n_distinct(object$metadata$patient_id),
    sections = dplyr::n_distinct(object$metadata$sample_id),
    genes = nrow(object$counts),
    spots = ncol(object$counts),
    nonzero_counts = Matrix::nnzero(object$counts),
    median_total_counts = stats::median(object$metadata$total_counts),
    median_detected_features = stats::median(object$metadata$detected_features),
    median_percent_mt = stats::median(object$metadata$percent_mt)
  )
}
