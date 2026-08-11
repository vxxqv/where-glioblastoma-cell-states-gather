# Modelling Where Glioblastoma Cell States Gather Across Patients

Glioblastoma cells do not appear in the same state everywhere. This project
asks whether their local surroundings help predict where different tumor cell
states gather across patients. The R-first analysis separates:

1. observed spatial evidence;
2. fitted predictive/statistical evidence; and
3. non-causal model counterfactuals.

No biological result is bundled or implied. Human cohort files are public but
must be obtained from their original repositories under their own terms. The
pipeline fails loudly when files, patient identifiers, spatial coordinates, raw
counts, or required signature definitions are missing.

## Frozen scientific specification

- Replication unit: patient; never a random cell/spot split.
- Discovery: Sonpatki et al. 2026 atlas, subject to source audit.
- Replication: Greenwald et al. 2024 and Ren et al. 2023.
- Primary endpoint: `mes_dominant`, a predeclared MES-like dominant-state label
  derived from continuous state scores; mixed/low-confidence locations are
  retained and excluded only in the predeclared primary endpoint analysis.
- Primary model: M4, a mixed-effects logistic conditional-state model with
  local niche axes, two pre-specified interactions, and section-local spatial
  lag terms.
- Primary validation: leave-one-patient-out (LOPO).
- Theory object: effective fitted state potential `U = -log(p + epsilon)`.
- Counterfactuals: standardized covariate shifts constrained to empirical
  support, with synchronous damped spatial fixed-point updates.
- External test: a locked cross-cohort spatial resistance program applied to
  matched primary/recurrent cohorts.

See `docs/model_specification.md` for the equations and claim boundaries.

## Repository status

The analysis code, configuration, validation checks, and synthetic numerical
tests are complete. The repository is intentionally **data-gated**: it cannot
generate research results until the public cohort files and the authoritative
Neftel et al. Table S2 signature file are placed at the paths declared in
`metadata/data_manifest.tsv` and `metadata/signatures/README.md`.

## Quick start

Requirements: R >= 4.4, Quarto, and a platform capable of installing
Bioconductor packages. Large datasets should be processed on a workstation or
HPC node with at least 64 GB RAM; 128 GB is preferable for combined atlases.

```r
source("scripts/bootstrap_renv.R")
renv::restore()
targets::tar_make(names = c(source_audit, manifest_validation))
targets::tar_make()
```

Run tests:

```r
testthat::test_dir("tests/testthat")
```

Render reports after the required targets exist:

```sh
quarto render reports/data_audit.qmd
quarto render reports/main_analysis.qmd
quarto render reports/robustness_report.qmd
quarto render reports/reproducibility_report.qmd
```

The optional Python numerical reference has no role in biological analysis. It
independently tests probability transforms and the fixed-point engine:

```sh
python -m unittest discover -s tests_py -v
```

## Data placement

1. Review `metadata/data_manifest.tsv`.
2. Download only from the declared accession/DOI pages.
3. Keep downloads immutable under `data_raw/<dataset_id>/`.
4. Record the actual filename, checksum, retrieval date, and access note in the
   manifest.
5. Add one row per section/sample to `metadata/sample_manifest.tsv`.
6. Add the authoritative state signatures as described in
   `metadata/signatures/README.md`.
7. Run `Rscript scripts/00_check_sources.R --local-only` before any analysis.

## Pipeline map

`_targets.R` implements the declared order:

source audit -> metadata -> reference/QC -> spatial cohorts -> state scores ->
niche scores -> spatial statistics -> M0-M4 LOPO models -> fitted landscape ->
counterfactuals -> recurrence validation -> robustness -> figures/tables.

Every figure target also writes its plotted data and a provenance sidecar. Raw
data, processed matrices, fitted models, and generated results are ignored by
Git unless a small synthetic fixture is explicitly whitelisted.

## Journal alignment

The intended journal is the *Journal of Theoretical Biology*. The repository
therefore centers a biological theory that can be rejected by held-out data,
not a generic bioinformatics reanalysis. `journal/JTB_requirements.md` records
the current submission constraints used for the later manuscript stage.

## License and citation

Code is released under the MIT License. Dataset licenses remain with their
original providers. Update the author placeholders in `CITATION.cff` and
`.zenodo.json` before creating a DOI-backed release.
