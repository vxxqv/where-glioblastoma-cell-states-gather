# Validation report

Validation date: 12 August 2026

- Repository structure and 43 required paths: passed.
- R delimiter and static structure scan across 34 files: passed.
- Dependency-free Python numerical reference: 5/5 tests passed.
- Code comment scan: passed; no comment lines or docstrings remain.
- Em dash scan: passed; no em dashes remain in the repository.
- Unfinished template text scan: passed.
- Project title and public author metadata: consistent.
- JSON release metadata: parsed successfully.
- Git whitespace check: passed.
- Source manifest: passed with one verified source and nine pending sources.
- GSE237183 source audit: passed for 13 IDH-wild-type sections from 5 patients,
  containing 25,488 spots and 78,180,393 nonzero expression values.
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
- Native R test suite: 78/78 checks passed under R 4.6.1 with no warnings or
  skips.
- Local source audit: passed without downloading data.
- Quarto 1.10.18: installed on the analysis workstation.

The Greenwald single-cohort stage is complete. The discovery cohort,
independent replication cohort, manuscript rendering, and DOI-backed release
remain pending.
