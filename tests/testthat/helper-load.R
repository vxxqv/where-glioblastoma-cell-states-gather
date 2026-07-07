test_environment <- environment()
r_directory <- if (dir.exists("R")) "R" else file.path("..", "..", "R")
invisible(lapply(
  sort(list.files(r_directory, pattern = "[.]R$", full.names = TRUE)),
  sys.source,
  envir = test_environment
))
