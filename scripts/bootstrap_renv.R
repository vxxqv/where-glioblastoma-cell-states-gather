required <- c("renv", "pak")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")

if (!file.exists("renv.lock")) {
  renv::init(bare = TRUE)
  pak::local_install_dev_deps(upgrade = FALSE)
} else {
  renv::restore(prompt = FALSE)
}

message("Dependencies are ready. Run tests and the pipeline before calling renv::snapshot().")
