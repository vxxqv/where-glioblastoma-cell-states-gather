# Modelling Where Glioblastoma Cell States Gather Across Patients

Glioblastoma is not one uniform mass of cells. Different parts of the same
tumour can favour different malignant cell states, and those patterns may vary
again from one patient to the next. This project asks a direct question: can the
local tissue environment predict where those states appear?

The analysis brings together public spatial datasets from several glioblastoma
cohorts. It scores four malignant states, measures six features of the nearby
microenvironment, and tests whether the same relationships hold in patients
that were not used to fit the model.

The spatial maps are not treated as movies. They show where cell states were
observed, not how individual cells moved between states over time. The same
care applies to the counterfactual analysis. It describes what the fitted model
does after a change in its inputs. It does not predict a treatment response.

## The question being tested

The four malignant states are NPC-like, OPC-like, AC-like, and MES-like. Their
local context is represented by hypoxia, glycolysis, ECM and
mechanotransduction, myeloid, vascular, and invasive or neuronal transcriptional
signals.

Five models are compared in a fixed order. M0 contains the basic adjustments.
M1 adds hypoxia. M2 adds the full set of local niche features. M3 adds two
interactions chosen before fitting. M4 adds information from neighbouring
locations. Each model is tested by leaving out one patient at a time.

Three kinds of evidence remain separate throughout the project:

1. Patterns measured directly in the spatial data
2. Relationships estimated by the fitted models
3. Non-causal scenarios calculated from those models

The mathematical definitions and reporting limits are recorded in
`docs/model_specification.md`.

## Current status

The Greenwald cohort is processed and validated locally. It contains 13
IDH-wild-type glioblastoma sections from five patients. The approved QC rules
retain 23,991 of 25,488 spots, and 22,944 of those spots match the authors'
CNA-derived malignancy scores. The six Neftel malignant-state modules and six
overlap-controlled niche axes pass their coverage and checksum checks.

The frozen leave-one-patient-out analysis has completed for models M0 through
M4. All 25 fits passed the convergence and Hessian checks. M4 improved log loss,
Brier score, AUROC, and AUPRC relative to M1 in every held-out patient. The
state landscapes use equal empirical representation from each patient, and all
33 unique counterfactual scenarios passed the numerical convergence and local
stability requirements. These Greenwald results remain a single-cohort stage.
The discovery and independent replication cohorts are still required before the
paper can make a multi-cohort claim.

Raw data, processed matrices, fitted objects, and generated results remain
excluded from GitHub. The repository contains the code and frozen analysis
rules needed to reproduce them from the declared sources.

## Running the project

The project requires R 4.4 or newer and Quarto. Combined spatial atlases should
be processed on a workstation or computing cluster with enough memory for the
selected cohorts.

Prepare the R environment:

```r
source("scripts/bootstrap_renv.R")
```

Check the source records and freeze the analysis settings:

```r
targets::tar_make(
  names = c(data_manifest, manifest_validation, frozen_analysis_specification)
)
```

Run the R tests before the full analysis:

```r
testthat::test_dir("tests/testthat")
```

Score the verified Greenwald sections sequentially:

```sh
Rscript scripts/05_score_malignant_states.R
```

Build the complete target graph after the canonical data are ready:

```r
targets::tar_make()
```

The small Python reference test checks the probability transform and spatial
fixed-point calculation independently. It does not analyse biological data.

```sh
python -m unittest discover -s tests_py -v
```

Render the reports after their required targets have completed:

```sh
quarto render reports/data_audit.qmd
quarto render reports/qc_report.qmd
quarto render reports/main_analysis.qmd
quarto render reports/robustness_report.qmd
quarto render reports/reproducibility_report.qmd
```

## Adding the public data

1. Review `metadata/data_manifest.tsv`.
2. Download each cohort from its declared accession or DOI page.
3. Keep the original downloads unchanged under `data_raw/<dataset_id>/`.
4. Record the filename, retrieval date, checksum, and access note.
5. Add one verified row per sample or section to
   `metadata/sample_manifest.tsv`.
6. Add the authoritative malignant-state signature file described in
   `metadata/signatures/README.md`.
7. Run `Rscript scripts/00_check_sources.R --local-only`.

The repository never guesses missing patient IDs or spatial coordinates. A new
source adapter is written only after the downloaded object has been inspected.

## Outputs

Figures are exported as PDF, SVG, PNG, and 500 dpi TIFF files. Each figure is
paired with its plotted data and a provenance record. Model tables, diagnostic
files, reports, and intermediate objects are generated through the target graph.

Raw data, processed matrices, fitted models, and generated results are excluded
from Git by default. The empty output folders are retained with `.gitkeep`
files so the intended structure remains visible.

## Journal and authorship

The planned journal is the *Journal of Theoretical Biology*.

Vivaan Patni

Independent Researcher, Dubai, United Arab Emirates

vivaanpatni2010@gmail.com

The code is released under the MIT License. Dataset rights remain with the
original providers.
