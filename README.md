# Modelling Where Glioblastoma Cell States Gather Across Patients Using Spatial Transcriptomic Data

[![Repository checks](https://github.com/vxxqv/where-glioblastoma-cell-states-gather/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/vxxqv/where-glioblastoma-cell-states-gather/actions/workflows/ci.yml)

[Verification and examples](docs/verification.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

[Versioned spatial analysis release](https://github.com/vxxqv/where-glioblastoma-cell-states-gather/releases/tag/v1-1)

Glioblastoma is not one uniform mass of cells. Different parts of the same
tumour can favour different malignant cell states, and those patterns may vary
again from one patient to the next. This project asks whether the local tissue
environment and tissue geometry can predict where those states appear in a new patient.

The analysis covers 126,367 spatial locations from 44 tissue sections and 21 patients in three public cohorts. Sonpatki is the discovery cohort. Greenwald and Ren provide external tests.

## Main result

A patient-balanced compositional model predicts NPC, OPC, AC, and MES probabilities together from six local programmes. Inductive simplex graph diffusion then shares probability vectors across nearby locations without seeing the held-out patient's state labels.

In nested patient-held-out testing, diffusion reduced four-state cross-entropy from 0.8310 to 0.8114 and multiclass Brier score from 0.0801 to 0.0682. Both improved in all 13 discovery patients. Cross-entropy also improved in all eight external patients, and a geometry-null test gave P = 0.005.

The earlier binary MES analysis remains as a focused secondary analysis. It reduced log loss from 0.1984 to 0.1718 in discovery and improved all eight external patients.

An exploratory external analysis found that patients with more spatially organized MES domains gained more from geometry at prediction time. The patient-level association was ρ = 0.893 with permutation P = 0.0118. It remained consistent across three neighborhood sizes and two error measures, but it did not generalize to every alternative definition of spatial organization.

These are predictive associations from cross-sectional tissue. They do not show cell movement, causality, or treatment response.

## Start with the published outputs

Inspect the [four-state performance table](tables/main/compositional_graph_performance.tsv) for the main metrics and the [external transfer table](tables/main/compositional_graph_external_transfer.tsv) for the held-out cohorts. The [figure reproduction guide](docs/how_to_reproduce_figures.md) connects outputs to the scripts that generated them.

## Setup

Install NumPy and pandas for the analysis and Pillow for the two figure scripts. Run `python -m pip install numpy pandas pillow`. Cohort preparation uses R 4.4 or later, as specified in [DESCRIPTION](DESCRIPTION). The repository includes an [R environment setup script](scripts/bootstrap_renv.R) for a separate checkout where you want to rerun the R stages.

## Reproduce the analysis

The numbered R scripts prepare and score the public cohorts. The main Python analysis uses NumPy and pandas.

```powershell
python -m unittest discover -s tests_py -v
python scripts/17_inductive_graph_diffusion.py
python scripts/21_spatial_gain_mechanism.py
python scripts/23_compositional_graph_diffusion.py
python scripts/24_compositional_benchmarks.py
python scripts/18_make_inductive_graph_figure.py
python scripts/22_make_spatial_gain_figure.py
```

Raw datasets are not redistributed. Sources and checksums are listed in `metadata/data_manifest.tsv`.

## Repository map

- `R/` contains cohort preparation and the original spatial models.
- `python/` contains the binary and four-state inductive spatial models.
- `scripts/` contains executable analysis stages.
- `tables/` contains compact reported results.
- `docs/` contains the model definitions and limitations.
- `workflow/` contains portable workflow descriptions.

## Author

Vivaan Patni, Independent Researcher, Dubai, United Arab Emirates

contact.vpatni@gmail.com

The code is released under the MIT License. Dataset rights remain with the
original providers.
