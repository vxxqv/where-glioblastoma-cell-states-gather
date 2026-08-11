run_rctd <- function(spatial_counts, coordinates, reference_counts, reference_labels, max_cores = 4L) {
  require_namespaces("spacexr", "RCTD/spacexr is required for the frozen Visium deconvolution path.")
  if (ncol(spatial_counts) != nrow(coordinates)) cli::cli_abort("Spatial counts and coordinates disagree.")
  if (ncol(reference_counts) != length(reference_labels)) cli::cli_abort("Reference counts and labels disagree.")
  puck <- spacexr::SpatialRNA(coords = as.data.frame(coordinates), counts = spatial_counts, nUMI = Matrix::colSums(spatial_counts))
  reference <- spacexr::Reference(reference_counts, reference_labels, Matrix::colSums(reference_counts))
  obj <- spacexr::create.RCTD(puck, reference, max_cores = max_cores)
  spacexr::run.RCTD(obj, doublet_mode = "full")
}

validate_deconvolution_weights <- function(weights, tolerance = 1e-6) {
  x <- as.matrix(weights)
  if (any(!is.finite(x)) || any(x < -tolerance)) cli::cli_abort("Invalid deconvolution weights.")
  rs <- rowSums(x)
  if (any(abs(rs - 1) > 0.05)) cli::cli_warn("Some deconvolution weight rows do not sum approximately to one.")
  invisible(TRUE)
}

