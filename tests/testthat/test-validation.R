testthat::test_that("recurrence testing rejects duplicate patient contexts", {
  scores <- tibble::tibble(
    patient_id = c("p1", "p1", "p1"),
    disease_context = c("primary", "primary", "recurrent"),
    program_score = c(0.1, 0.2, 0.3)
  )
  testthat::expect_error(paired_recurrence_test(scores), "one value")
})

testthat::test_that("manifest summary keeps ready and pending counts separate", {
  directory <- withr::local_tempdir()
  writeLines("source", file.path(directory, "source.txt"))
  manifest <- tibble::tibble(
    dataset_id = c("d1", "d2"),
    patient_id = NA_character_,
    sample_id = NA_character_,
    platform = "spatial",
    disease_context = "primary",
    modality = "spatial_transcriptomics",
    source_accession = c("a1", "a2"),
    source_url = c("https://example.org/a1", "https://example.org/a2"),
    expected_filename = c("source.txt", NA_character_),
    sha256 = c(sha256_file(file.path(directory, "source.txt")), NA_character_),
    local_raw_path = c(directory, directory),
    local_processed_path = c(directory, directory),
    status = c("ready", "manual_download_required")
  )
  result <- validate_data_manifest(manifest)
  testthat::expect_equal(result$ready, 1)
  testthat::expect_equal(result$pending, 1)
})

testthat::test_that("QC count proposals use robust log-scale bounds", {
  meta <- tibble::tibble(sample_id = "s1", detected_features = 100:109, total_counts = 1000:1009, percent_mt = seq(1, 10))
  result <- propose_qc_thresholds(meta)
  testthat::expect_equal(result$min_features, robust_log_qc_bound(meta$detected_features, 3, -1))
  testthat::expect_equal(result$max_counts, robust_log_qc_bound(meta$total_counts, 5, 1))
  testthat::expect_gt(result$min_features, 0)
  testthat::expect_identical(result$status, "proposal_requires_visual_review")
  testthat::expect_error(apply_qc_thresholds(meta, result), "reviewed")
})
