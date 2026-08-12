# Validation report

Validation date: 12 August 2026

- Repository structure and 43 required paths: passed.
- R delimiter and static structure scan across 33 files: passed.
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
- Biological interpretation: not generated.
- Native R test suite: passed under R 4.6.1.
- Local source audit: passed without downloading data.
- Quarto 1.10.18: installed on the analysis workstation; manuscript rendering
  is deferred until biological results exist.

Canonical feature assembly, predictive modelling, manuscript rendering, and
DOI-backed release remain pending.
