invisible(lapply(c("R/utilities.R", "R/validation.R"), source))
verify_locked_program()
path <- "data_processed/recurrence/locked_program_scores.tsv"
if (!file.exists(path)) cli::cli_abort("Missing recurrence score table: {.path {path}}")
scores <- readr::read_tsv(path, show_col_types = FALSE)
result <- paired_recurrence_test(scores)
atomic_write_tsv(result, "tables/main/external_recurrence_validation.tsv")
