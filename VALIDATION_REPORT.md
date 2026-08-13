# Validation report

- Repository structure and 43 required paths: passed.
- R parsing across 67 files: passed.
- Dependency-free Python numerical reference: 5/5 tests passed.
- Code comment scan: passed; no comment lines or docstrings remain.
- Em dash scan: passed; no em dashes remain in the repository.
- Unfinished template text scan: passed.
- Project title and public author metadata: consistent.
- JSON release metadata: parsed successfully.
- Git whitespace check: passed.
- Sonpatki source processing: passed for 28 IDH-wild-type glioblastoma sections
  from 13 patients.
- Sonpatki QC: passed for 97,265 of 100,488 input locations.
- Sonpatki canonical feature assembly: passed with aligned state, niche,
  malignancy, and coordinate fields.
- Sonpatki leave-one-patient-out modelling: passed for models M0 through M4.
- Sonpatki M4 versus M1 comparison: log loss and Brier score improved in 13 of
  13 patients; AUROC and AUPRC improved in 11 of 12 evaluable patients.
- GSE237183 source audit: passed for 13 IDH-wild-type sections from five
  patients, containing 25,488 spots and 78,180,393 nonzero expression values.
- Official Neftel Table S2 import: passed for 289 module and gene pairs across
  six malignant-state modules, with no duplicate pairs.
- Greenwald signature coverage: passed, ranging from 94.0% to 98.0% across the
  six modules.
- Sequential UCell scoring: passed under UCell 2.16.0 for all 25,488 spots in
  13 sections, with no missing scores or duplicated feature keys.
- State-score output integrity: passed for 13 compressed files; probability
  rows sum to one and all recorded SHA256 checksums match.
- Greenwald QC review: approved; 23,991 of 25,488 spots pass the frozen
  section-specific rules, and all spots remain traceable through explicit flags.
- MSigDB Hallmark import: passed for the 2026.1.Hs hypoxia and glycolysis sets,
  with 200 unique genes in each frozen set.
- Outcome-predictor overlap control: passed for all six niche axes after removal
  of malignant-state signature genes; the largest removed fraction is below the
  frozen 35% limit.
- Sequential niche scoring: passed for 13 sections and 25,488 spots, with six
  finite UCell scores per spot, minimum signature coverage of 98.3%, and matching
  SHA256 checksums.
- Canonical feature assembly: passed for 22,944 QC-passing spots with matched
  author CNA malignancy scores across 13 sections and 5 patients. No CNA values
  were imputed.
- Section-local graph construction: passed with no edges connecting different
  tissue sections or patients.
- Frozen leave-one-patient-out modelling: passed for all 25 patient-by-model
  fits. Convergence and positive-definite Hessian checks passed throughout.
- M4 versus M1 patient-level comparison: all five patients improved for log
  loss, Brier score, AUROC, and AUPRC. The median improvements were 0.350,
  0.103, 0.270, and 0.183, respectively.
- Registered spatial statistics: passed for six niche axes using 1,000
  permutations restricted within tissue section and Benjamini-Hochberg
  adjustment.
- Patient-balanced state landscapes: passed using 100 deterministic empirical
  reference locations from each patient and explicit empirical-support masks.
- Counterfactual calculations: passed for 33 unique scenarios. Every scenario
  converged, remained locally stable, and met the residual tolerance.
- Ren external transfer: passed for 6,158 quality-controlled locations from
  three sections and three patients.
- Ren M4 versus M1 comparison: log loss and Brier score improved in all three
  patients; AUROC and AUPRC improved in both evaluable patients.
- Cross-cohort spatial tests: 17 of 18 programme associations were supported
  after 1,000 section-preserving permutations and Benjamini-Hochberg adjustment.
- Robustness analysis: all 78 patient-held-out programme-ablation fits and the
  final models using 4, 8, or 12 neighbours converged. The directions of both
  neighbourhood coefficients were consistent.
- Final model: passed convergence and positive-Hessian checks on 97,265
  Sonpatki locations.
- Final state landscapes: 76.3% and 72.0% of their respective grids remained
  inside empirical support.
- Counterfactual support: 94.6% across the 33 registered scenarios, with a
  maximum residual below 0.000001.
- Native R test suite: passed under R 4.6.1 with no failures.
- Local source audit: passed without downloading data.
- Quarto 1.10.18: installed on the analysis workstation.
- Final output assembly: passed for five main figures, four supplementary
  figures, five main tables, and five supplementary tables.
- TIFF validation: all nine figures are 500 dpi.

The three-cohort computational analysis is complete. Manuscript preparation and
the DOI-backed software release remain.
