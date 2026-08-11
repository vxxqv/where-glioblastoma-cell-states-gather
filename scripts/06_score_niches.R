source("R/utilities.R"); source("R/io.R"); source("R/models.R"); source("R/pipeline.R")
x <- read_canonical_features()
axes <- read_yaml_config("config/model.yml")$models$M2
assert_no_missing(x, axes, "niche scores")
if (any(vapply(x[axes], function(z) any(!is.finite(z)), logical(1)))) cli::cli_abort("Niche scores contain non-finite values.")
message("Validated all predeclared niche axes. Names retain proxy-safe language.")
