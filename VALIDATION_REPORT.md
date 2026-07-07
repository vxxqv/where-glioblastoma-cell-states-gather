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
- Biological results: not generated.
- Native R test suite: passed under R 4.6.1.
- Local source audit: passed without downloading data.
- Quarto 1.10.18: installed on the analysis workstation; manuscript rendering
  is deferred until biological results exist.

The remaining scientific dependencies, malignant-state scoring, full data
processing, manuscript rendering, and DOI-backed release remain pending.
