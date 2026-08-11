# Validation report

Validation date: 11 August 2026

- Repository structure and required filenames: passed.
- R delimiter/static structure scan: passed.
- Dependency-free Python numerical reference: 5/5 tests passed.
- Code comment scan: passed; no comment lines or docstrings remain.
- Em dash scan: passed; no em dashes remain in the repository.
- Source manifest: present; no dataset is falsely marked downloaded or ready.
- Biological results: not generated.
- Native R test suite: not executed in the build environment because `Rscript`
  is not installed.
- Quarto rendering: not executed in the build environment because Quarto is not
  installed.

The R and Quarto checks must be run on the analysis workstation before creating
the final `renv.lock` or DOI-backed `v1.0.0` release.
