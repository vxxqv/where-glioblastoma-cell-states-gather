# Immediate handoff

1. Extract this repository to a workstation/HPC project directory.
2. Replace author placeholders in `DESCRIPTION`, `CITATION.cff`, and
   `.zenodo.json`.
3. Create a GitHub repository named `spatial-state-landscape-gbm` and upload
   the extracted repository contents (the README must be at repository root).
4. Download cohorts manually from the accession pages listed in
   `metadata/data_manifest.tsv`; do not commit human-level data to Git.
5. Populate both manifests and produce the canonical Parquet table according
   to `docs/canonical_feature_contract.md`.
6. On a machine with R >= 4.4 and Quarto, run:

```r
source("scripts/bootstrap_renv.R")
targets::tar_make(names = c(data_manifest, manifest_validation, frozen_analysis_specification))
testthat::test_dir("tests/testthat")
targets::tar_make()
```

7. Send back the GitHub URL. After a clean full run, create release `v1.0.0`,
   archive it with Zenodo, and send back the version DOI plus the generated
   `tables/`, `figures/`, and rendered `reports/` outputs.

Do not write a results section from unexecuted code. The later manuscript stage
can draft title, abstract framing, Introduction, Methods, theory, and reporting
language immediately, but numerical Results must come from the frozen run.
